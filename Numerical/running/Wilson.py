"""Wilson coefficient representations and evolution with explicit gamma or supplied EFT1 coupling tensors."""
from __future__ import annotations

from Numerical.running.WilsonBeta import (
    Couplings, TERMS, _finite, check_gauge_basis, collinear, master_beta,
    total_beta, light_beta, candidate_beta, six_term_beta,
)

# Explicit source anomalous dimensions
# Shared conditional ordered-coordinate Wilson evolution (complex- and real-linear).
#
# This is a *solver*, not a derivation of gamma. The source must supply the
# complete ordered-coordinate basis (including flavour axes and all components)
# and its anomalous-dimension samples with compatible normalization. Without
# that source no Wilson evolution is claimed. All reported runs are conditional
# until the matched Matchete-RGBeta operator/coupling dictionary is certified.
import math
from typing import Any, Mapping

import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp
from scipy.sparse import coo_matrix, csr_matrix
from hashlib import sha256
from pathlib import Path
import json

LOOP = 1 / (16 * math.pi ** 2)


def _matrix(raw: Mapping[str, Any], n: int) -> np.ndarray:
    r = np.asarray(raw["real"], dtype=float)
    im = np.asarray(raw["imag"], dtype=float)
    if r.shape != (n, n) or im.shape != (n, n):
        raise ValueError("Expected separate real and imaginary NxN gamma matrices")
    a = r + 1j * im
    if not np.isfinite(a).all():
        raise ValueError("Expected finite NxN anomalous-dimension matrix")
    return a


def validate_gamma(payload: Mapping[str, Any], coordinates: list[str],
                   mu_f: float, mu_s: float) -> tuple[np.ndarray, np.ndarray]:
    """Validate explicit source and sample order; no guessed missing entries."""
    if payload.get("format") != "t3-explicit-ordered-wilson-gamma-v1":
        raise ValueError("Unrecognized Wilson anomalous-dimension source format")
    if payload.get("coordinates") != coordinates or len(coordinates) != len(set(coordinates)):
        raise ValueError("Gamma basis does not exactly match ordered tensor coordinates")
    if payload.get("equation") != "16pi2*dC/dlnmu=Gamma(mu)@C":
        raise ValueError("Unverified gamma normalization/sign convention")
    if payload.get("basis") != "ordered_Matchete_real_components_with_flavour":
        raise ValueError("Gamma not in the same ordered scalar/lepton/flavour basis")
    raw = payload.get("samples")
    if not isinstance(raw, list) or len(raw) < 2:
        raise ValueError("At least two gamma samples required")
    mus = np.array([float(x["mu_gev"]) for x in raw])
    if not np.isfinite(mus).all() or np.any(mus <= 0):
        raise ValueError("Invalid gamma sampling scales")
    if not np.all(np.diff(mus) > 0):
        raise ValueError("Gamma sample scales must be strictly increasing")
    if not (mus[0] <= mu_s < mu_f <= mus[-1]):
        raise ValueError("Gamma samples do not cover both EFT1 thresholds")
    arr = np.stack([_matrix(x["gamma"], len(coordinates)) for x in raw])
    return np.log(mus), arr


def _solve_explicit_complex_linear(initial_values, log_scales, matrices,
                                   mu_f, mu_s, points, rtol, atol):
    initial, final = math.log(mu_f), math.log(mu_s)

    def rhs(t, c):
        hi = min(max(int(np.searchsorted(log_scales, t, side="right")), 1),
                 len(log_scales)-1)
        lo = hi-1
        alpha = (t-log_scales[lo])/(log_scales[hi]-log_scales[lo])
        return LOOP*((matrices[lo]*(1-alpha)+matrices[hi]*alpha) @ c)

    return solve_ivp(rhs, (initial, final), initial_values,
                     t_eval=np.linspace(initial, final, points),
                     rtol=rtol, atol=atol, method="DOP853")


def evolve_explicit_gamma(boundary: np.ndarray, coordinates: list[str],
                          gamma: Mapping[str, Any], mu_f: float, mu_s: float,
                          *, points: int = 41, rtol: float = 1e-8,
                          atol: float = 1e-11) -> dict:
    """Solve dC/dln(mu)=Gamma(mu) C/(16pi²) on an explicit complete basis."""
    if not (math.isfinite(mu_f) and math.isfinite(mu_s) and mu_f > mu_s > 0):
        raise ValueError("Require finite mu_F > mu_S > 0")
    if points < 2 or points > 10001:
        raise ValueError("2 <= points <= 10001 required")
    v = np.asarray(boundary, dtype=complex)
    if v.shape != (len(coordinates),) or not np.isfinite(v).all():
        raise ValueError("Boundary vector does not match gamma coordinates")
    times, matrices = validate_gamma(gamma, coordinates, mu_f, mu_s)
    sol = _solve_explicit_complex_linear(v, times, matrices, mu_f, mu_s,
                                          points, rtol, atol)
    if not sol.success or sol.y.shape != (len(coordinates), points) or not np.isfinite(sol.y).all():
        raise RuntimeError(f"Wilson ODE solver failed: {sol.message}")
    return {
        "status": "ConditionalExplicitGammaNumericalTransport",
        "physical_matching_certified": False,
        "gamma_generated_by_this_module": False,
        "complete_gamma_verified_by_this_module": False,
        "coordinates": coordinates,
        "scales_gev": np.exp(sol.t).tolist(),
        "start_real": sol.y[:, 0].real.tolist(),
        "start_imag": sol.y[:, 0].imag.tolist(),
        "end_real": sol.y[:, -1].real.tolist(),
        "end_imag": sol.y[:, -1].imag.tolist(),
        "nfev": int(sol.nfev),
        "relative_change": float(np.linalg.norm(sol.y[:, -1] - v) / max(np.linalg.norm(v), 1e-300)),
    }

# Source-bound ordered tensor and explicit complex-linear evolution.
FORMAT = "t3-ordered-source-flavour-and-real-scalar-tensor-v1"
STATUS = "OrderedNumericalRealComponentTensorFromMatchete"
GAMMA_FORMAT = "t3-explicit-ordered-wilson-gamma-v1"
MODELS = tuple(f"{family}_{a:+d}" for family, alphas in {
    'A':(-4,-2,0), 'B':(-3,-1,1), 'C':(-3,-1,1),
    'D':(-2,0,2), 'E':(-4,-2,0,2)
}.items() for a in alphas)


def tag(model: str) -> str:
    if model not in MODELS:
        raise ValueError(f"Unknown model {model!r}")
    return model.replace('+', 'p').replace('-', 'm')


def read_json(path: Path) -> dict:
    obj = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object at {path}")
    return obj


def digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def save_json(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def _finite_matrix(raw: Any) -> np.ndarray:
    if not isinstance(raw, Mapping):
        raise ValueError('Missing complex flavour matrix')
    try:
        real = np.asarray(raw['real'], dtype=float)
        imag = np.asarray(raw['imag'], dtype=float)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError('Malformed complex flavour matrix') from exc
    if real.shape != (3,3) or imag.shape != (3,3):
        raise ValueError('Flavour matrix must be 3x3')
    result = real + 1j*imag
    if not np.isfinite(result).all():
        raise ValueError('Nonfinite flavour matrix')
    return result


def boundary_coordinates(payload: Mapping[str, Any], model: str) -> tuple[list[str], np.ndarray, dict]:
    """Source-order-preserving coordinates. No physical symmetrization."""
    if payload.get('model') != model or payload.get('format') not in (
        FORMAT, 't3-mixed-native-matchete-ordered-tensor-v1'
    ) or payload.get('status') != STATUS:
        raise ValueError(f'{model}: invalid v3 ordered tensor format/status')
    if (payload.get('scalar_basis_explicit') is not True or
        payload.get('matchete_cg_contractions_retained') is not True or
        payload.get('external_three_family_flavour_order_not_symmetrized') is not True):
        raise ValueError(f'{model}: scalar, CG or flavour provenance not verified')
    if payload.get('canonical_C_ijab_normalization_certified') is not False:
        raise ValueError('Unexpected canonical normalization claim or missing flag')
    mu_f = float(payload.get('mu_F_gev', float('nan')))
    if not math.isfinite(mu_f) or mu_f <= 0:
        raise ValueError('Invalid fermion threshold scale')
    from Numerical.sources.OperatorBasis import scalar_basis
    basis = scalar_basis(model)
    operators = payload.get('operators')
    if not isinstance(operators, list) or not operators or len(operators) != payload.get('tree_operator_count_PL'):
        raise ValueError('Incorrect PL operator count')
    labels: list[str] = []
    values: list[complex] = []
    seen_terms = set()
    component_count = 0
    for operator in operators:
        source = operator.get('source_index')
        if not isinstance(source, int) or source <= 0 or source in seen_terms:
            raise ValueError('Invalid or duplicate source operator index')
        seen_terms.add(source)
        if operator.get('ordered_not_canonical_symmetrized') is not True:
            raise ValueError('Missing ordered operator metadata')
        if operator.get('real_scalar_dimension_including_higgs') != basis.total_dimension:
            raise ValueError('Scalar real-coordinate basis mismatch')
        if operator.get('basis_scalar_fields') != basis.dimensions:
            raise ValueError('Scalar species/dimension mismatch')
        components = operator.get('components')
        if not isinstance(components, list) or not components or len(components) != operator.get('component_count'):
            raise ValueError('Invalid real-component count')
        component_count += len(components)
        seen_component = set()
        for component in components:
            i,j = component['lepton_su2']
            a,b = component['scalar_real']
            key = (i,j,a,b)
            if key in seen_component or i not in (1,2) or j not in (1,2) or not (
                isinstance(a,int) and isinstance(b,int) and 1<=a<=basis.total_dimension and 1<=b<=basis.total_dimension
            ):
                raise ValueError('Invalid or duplicate ordered SU2/scalar component')
            seen_component.add(key)
            m = _finite_matrix(component['ordered_flavour_coefficient_gev_inv'])
            for p in range(3):
                for q in range(3):
                    labels.append(f'term{source}:L{i}{j}:S{a},{b}:F{p+1}{q+1}')
                    values.append(m[p,q])
    if component_count != payload.get('total_ordered_real_component_count') or len(labels) != len(set(labels)):
        raise ValueError('Inconsistent total tensor component count')
    return labels, np.asarray(values, dtype=np.complex128), {
        'model':model, 'mu_F_gev':mu_f,
        'tree_operator_count_PL':len(operators),
        'ordered_real_component_count':component_count,
        'nonzero_ordered_flavour_coordinates':len(labels),
        'scalar_real_dimension':basis.total_dimension,
        'boundary_l2_norm_gev_inv':float(np.linalg.norm(values)),
        'coordinate_basis':'ordered_Matchete_real_components_with_flavour',
        'canonical_C_ijab_normalization_certified':False,
        'physical_eft1_wilson_rge_certified':False,
    }



def aggregate_source_coordinates(
    source_labels: list[str], source_values: np.ndarray
) -> tuple[list[str], np.ndarray]:
    """Sum distinct Matchete source terms onto identical ordered LLSS coordinates.

    This is linear addition only. It does not impose i<->j or a<->b
    symmetry, infer physical operator normalization, or discard conjugates.
    A term index is not a physical operator index; retaining it in the gamma
    basis would incorrectly keep separate copies of one operator component.
    """
    if source_values.shape != (len(source_labels),) or len(source_labels) != len(set(source_labels)):
        raise ValueError('Malformed independent source-term coordinates')
    merged: dict[str, complex] = {}
    for label, coefficient in zip(source_labels, source_values):
        if not label.startswith('term') or ':' not in label:
            raise ValueError('Malformed term-labelled coordinate')
        _, physical = label.split(':', 1)
        if not physical.startswith('L') or ':S' not in physical or ':F' not in physical:
            raise ValueError('Malformed ordered physical coordinate')
        key = physical
        merged[key] = merged.get(key, 0j) + coefficient
    coords = sorted(merged)
    return coords, np.asarray([merged[k] for k in coords], dtype=np.complex128)

def verify_batch(root: Path) -> dict[str, dict]:
    """Require exact 16-model v3 inventory; never accept stale/partial summaries."""
    root = Path(root)
    summary = read_json(root/'summary.json')
    rows = summary.get('results')
    if (summary.get('format') != FORMAT or
        summary.get('ordered_real_tensor_count') != 16 or
        summary.get('blocked_count') != 0 or not isinstance(rows, list) or len(rows) != 16):
        raise ValueError('Expected successful complete 16-model v3 batch')
    if len({row.get('model') for row in rows}) != 16 or {row.get('model') for row in rows} != set(MODELS):
        raise ValueError('Incomplete or duplicate v3 model inventory')
    result = {}
    for row in rows:
        model = row['model']
        path = root/tag(model)/'ordered_tensor.json'
        if row.get('status') != STATUS or not path.is_file():
            raise ValueError(f'{model}: ordered_tensor.json absent or blocked')
        if row.get('tensor_sha256') and row['tensor_sha256'] != digest(path):
            raise ValueError(f'{model}: boundary digest changed')
        raw = read_json(path)
        coordinates, initial, report = boundary_coordinates(raw,model)
        if (row.get('tree_operator_count_PL') != report['tree_operator_count_PL'] or
            row.get('real_component_count') != report['ordered_real_component_count']):
            raise ValueError(f'{model}: summary count disagrees with tensor')
        result[model] = {**report, 'tensor_sha256':digest(path),
                         'tensor_file':str(path), 'coordinates':coordinates,
                         'initial':initial}
    return result


def extend_to_gamma_basis(
    initial_labels: list[str], initial_values: np.ndarray, gamma: Mapping[str, Any]
) -> tuple[list[str], np.ndarray, int]:
    """Embed tree support in a gamma-complete basis, leaving new modes zero.

    Crucial: the gamma source must explicitly enumerate *all* outputs which it
    can mix into, even when those coefficients vanish at the matching boundary.
    Merely evolving the sparse support is NOT closed under an RGE.
    """
    full = gamma.get('coordinates')
    if not isinstance(full, list) or len(full) != len(set(full)) or not all(
        isinstance(k, str) and k for k in full
    ):
        raise ValueError('Gamma coordinate inventory invalid')
    if len(initial_labels) != len(set(initial_labels)) or initial_values.shape != (len(initial_labels),):
        raise ValueError('Invalid ordered matching boundary vector')
    if not set(initial_labels).issubset(full):
        raise ValueError('Gamma basis omits source boundary components')
    if gamma.get('closure_includes_zero_boundary_components') is not True:
        raise ValueError('Missing explicit closure inventory declaration')
    positions = {coord:i for i,coord in enumerate(full)}
    init = np.zeros(len(full),dtype=complex)
    for label,z in zip(initial_labels,initial_values):
        init[positions[label]] = z
    return full,init,len(full)-len(initial_labels)


def evolve_given_gamma(
    raw: Mapping[str,Any], model: str, tensor_sha256: str,
    gamma: Mapping[str, Any], *, npoints:int=41, max_dim:int=2500
) -> dict:
    """Numerical evolution only with an explicitly provided gamma source.

    This is *conditional* transport: no physical C_ijab interpretation is made.
    """
    if not isinstance(npoints,int) or not 2<=npoints<=501:
        raise ValueError('Require 2..501 trajectory points')
    source_labels,source_values,report=boundary_coordinates(raw, model)
    labels,base=aggregate_source_coordinates(source_labels,source_values)
    if gamma.get('format') != GAMMA_FORMAT or gamma.get('model') != model:
        raise ValueError('Gamma model/format mismatch')
    if gamma.get('ordered_tensor_sha256') != tensor_sha256:
        raise ValueError('Gamma source not bound to this ordered tensor SHA-256')
    coordinates,c0,generated = extend_to_gamma_basis(labels,base,gamma)
    if len(coordinates)>max_dim or max_dim<1:
        raise ValueError('Gamma dimension exceeds explicit --max-gamma-dim')
    mu_f=report['mu_F_gev']
    mu_s=float(gamma.get('mu_S_gev',float('nan')))
    if not (math.isfinite(mu_s) and 0<mu_s<mu_f):
        raise ValueError('Invalid scalar threshold')
    if 'mu_F_gev' in gamma and float(gamma['mu_F_gev']) != mu_f:
        raise ValueError('Gamma mu_F inconsistent with tensor')
    logs,mats=validate_gamma(gamma,coordinates,mu_f,mu_s)
    sol = _solve_explicit_complex_linear(c0, logs, mats, mu_f, mu_s,
                                          npoints, 1e-8, 1e-11)
    if not sol.success or sol.y.shape != (len(coordinates),npoints) or not np.isfinite(sol.y).all():
        raise RuntimeError('Conditional gamma solver failed: '+sol.message)
    # Retain all trajectory points, including source-zero modes generated by RG mixing.
    return {
        'format':'t3-conditional-explicit-ordered-source-gamma-trajectory-v1',
        'model':model,'status':'ConditionalExplicitGammaNumericalTransport',
        'ordered_tensor_sha256':tensor_sha256,
        'coordinates':coordinates,'tree_support_coordinates':len(labels),
        'matched_source_flavour_coordinates':len(source_labels),
        'closure_zero_initial_coordinates':generated,
        'equation':'16pi2*dC/dlnmu=Gamma(mu)@C',
        'mu_F_gev':mu_f,'mu_S_gev':mu_s,
        'scales_gev':np.exp(sol.t).tolist(),
        'trajectory_real':sol.y.T.real.tolist(),
        'trajectory_imag':sol.y.T.imag.tolist(),
        'nfev':int(sol.nfev),
        'relative_change':float(np.linalg.norm(sol.y[:,-1]-c0)/max(np.linalg.norm(c0),1e-300)),
        'physical_eft1_wilson_rge_certified':False,
        'canonical_C_ijab_normalization_certified':False,
        'gamma_derived_by_this_module':False,
        'scalar_threshold_matching_performed':False,
    }


# General real-linear sparse gamma; retain conjugate(C) contributions.
REAL_LINEAR_FORMAT = 't3-explicit-ordered-wilson-real-linear-gamma-v1'
EQUATION = '16pi2*dC/dlnmu=A(mu)@C+B(mu)@conjugate(C)'
BASIS = 'ordered_Matchete_real_components_with_flavour'


def parse_sparse_matrix(payload: Mapping[str, Any], n: int, *, max_nnz: int = 2_000_000) -> csr_matrix:
    """Read a sparse matrix in COO coordinates. No unlisted-row inference."""
    if not isinstance(payload, Mapping) or payload.get('format') != 'complex-coo-v1':
        raise ValueError('Expected explicit complex-coo-v1 matrix')
    if payload.get('shape') != [n, n]:
        raise ValueError('Matrix shape differs from full coordinate basis')
    rows = payload.get('row')
    cols = payload.get('col')
    re = payload.get('real')
    im = payload.get('imag')
    if not all(isinstance(v, list) for v in (rows, cols, re, im)):
        raise ValueError('COO requires row, col, real, imag arrays')
    size = len(rows)
    if size != len(cols) or size != len(re) or size != len(im) or size > max_nnz:
        raise ValueError('Inconsistent or excessive sparse matrix entry count')
    if not all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v < n for v in rows + cols):
        raise ValueError('Sparse indices outside basis')
    if len(set(zip(rows, cols))) != size:
        raise ValueError('Duplicate sparse matrix coordinate')
    real, imag = np.asarray(re, dtype=float), np.asarray(im, dtype=float)
    if not np.isfinite(real).all() or not np.isfinite(imag).all():
        raise ValueError('Nonfinite matrix coefficient')
    return coo_matrix((real + 1j * imag, (rows, cols)), shape=(n, n)).tocsr()


def encode_sparse_matrix(matrix: Any) -> dict:
    """Canonical small/test/sample matrix serializer (not a gamma generator)."""
    coo = csr_matrix(matrix, dtype=np.complex128).tocoo()
    return {'format':'complex-coo-v1', 'shape':list(coo.shape),
            'row':coo.row.tolist(), 'col':coo.col.tolist(),
            'real':coo.data.real.tolist(), 'imag':coo.data.imag.tolist()}


def validate_real_linear_source(gamma: Mapping[str, Any], source_coordinates: list[str],
                                tensor_sha256: str, model: str, mu_f: float, *,
                                max_dim: int = 20000) -> tuple[list[str], np.ndarray, list[csr_matrix], list[csr_matrix]]:
    if gamma.get('format') != REAL_LINEAR_FORMAT or gamma.get('equation') != EQUATION:
        raise ValueError('Unsupported real-linear Wilson equation/format')
    if gamma.get('basis') != BASIS or gamma.get('model') != model:
        raise ValueError('Wilson basis or model mismatch')
    if gamma.get('ordered_tensor_sha256') != tensor_sha256:
        raise ValueError('Gamma coefficients not tied to exact boundary SHA-256')
    if gamma.get('closure_includes_zero_boundary_components') is not True:
        raise ValueError('Gamma source must declare its complete closure')
    if gamma.get('conjugate_term_included') is not True:
        raise ValueError('Gamma source must explicitly account for C* contributions')
    if 'mu_F_gev' in gamma and float(gamma['mu_F_gev']) != mu_f:
        raise ValueError('Matching threshold differs from gamma source')
    labels = gamma.get('coordinates')
    if not isinstance(labels, list) or not all(isinstance(x,str) and x for x in labels):
        raise ValueError('Invalid full gamma coordinate inventory')
    if not 1 <= len(labels) <= max_dim or len(labels) != len(set(labels)):
        raise ValueError('Duplicate, empty or oversized gamma coordinate basis')
    if len(set(source_coordinates)) != len(source_coordinates) or not set(source_coordinates).issubset(labels):
        raise ValueError('Gamma basis omits/duplicates nonzero boundary coordinate')
    samples = gamma.get('samples')
    if not isinstance(samples, list) or len(samples) < 2:
        raise ValueError('At least two A/B samples required')
    n = len(labels)
    mus, A, B = [], [], []
    for sample in samples:
        if not isinstance(sample, Mapping) or set(('mu_gev','A','B')) - set(sample):
            raise ValueError('Each sample requires mu_gev, A, B (even if B=0)')
        mu = float(sample['mu_gev'])
        if not math.isfinite(mu) or mu <= 0:
            raise ValueError('Invalid gamma sampling scale')
        mus.append(mu)
        A.append(parse_sparse_matrix(sample['A'], n))
        B.append(parse_sparse_matrix(sample['B'], n))
    scales = np.asarray(mus, dtype=float)
    if not np.all(np.diff(scales) > 0):
        raise ValueError('Gamma scales must be strictly increasing')
    mu_s = float(gamma.get('mu_S_gev', float('nan')))
    if not math.isfinite(mu_s) or not 0 < mu_s < mu_f:
        raise ValueError('Require 0 < mu_S < mu_F')
    if not (scales[0] <= mu_s and mu_f <= scales[-1]):
        raise ValueError('A/B samples do not cover both thresholds')
    return labels, np.log(scales), A, B


def evolve_real_linear(boundary_coords: list[str], boundary_values: np.ndarray,
                       gamma: Mapping[str, Any], *, model: str,
                       tensor_sha256: str, mu_f: float,
                       points: int = 41, max_dim: int = 20000,
                       rtol: float = 1e-9, atol: float = 1e-12) -> dict:
    """Evolve a *conditional* RGE with explicitly supplied A, B, closure basis."""
    if not isinstance(points, int) or not 2 <= points <= 501:
        raise ValueError('Require 2..501 samples')
    boundary = np.asarray(boundary_values, dtype=np.complex128)
    if boundary.shape != (len(boundary_coords),) or not np.isfinite(boundary).all():
        raise ValueError('Invalid ordered boundary vector')
    labels, log_mu, A, B = validate_real_linear_source(
        gamma, boundary_coords, tensor_sha256, model, mu_f, max_dim=max_dim)
    position = {x:i for i,x in enumerate(labels)}
    initial = np.zeros(len(labels), dtype=np.complex128)
    for label, val in zip(boundary_coords, boundary):
        initial[position[label]] = val

    def derivative(t: float, z: np.ndarray) -> np.ndarray:
        high = min(max(int(np.searchsorted(log_mu, t, side='right')), 1), len(log_mu)-1)
        low = high-1
        frac = (t-log_mu[low]) / (log_mu[high]-log_mu[low])
        linear = ((1-frac)*(A[low] @ z) + frac*(A[high] @ z))
        antilinear = ((1-frac)*(B[low] @ z.conjugate()) + frac*(B[high] @ z.conjugate()))
        return LOOP * (linear + antilinear)

    t0 = math.log(mu_f)
    t1 = math.log(float(gamma['mu_S_gev']))
    sol = solve_ivp(derivative, (t0, t1), initial,
                    t_eval=np.linspace(t0,t1,points), rtol=rtol, atol=atol,
                    method='DOP853')
    if not sol.success or sol.y.shape != (len(labels),points) or not np.isfinite(sol.y).all():
        raise RuntimeError('Real-linear Wilson ODE failed: '+sol.message)
    end = sol.y[:, -1]
    return {'format':'t3-conditional-real-linear-ordered-wilson-trajectory-v1',
            'status':'ConditionalRealLinearGammaTransport', 'model':model,
            'equation':EQUATION, 'ordered_tensor_sha256':tensor_sha256,
            'mu_F_gev':mu_f, 'mu_S_gev':float(gamma['mu_S_gev']),
            'coordinates':labels, 'source_coordinate_count':len(boundary_coords),
            'zero_initial_closure_coordinates':len(labels)-len(boundary_coords),
            'scales_gev':np.exp(sol.t).tolist(),
            'trajectory_real':sol.y.T.real.tolist(),
            'trajectory_imag':sol.y.T.imag.tolist(),
            'initial_norm_gev_inv':float(np.linalg.norm(initial)),
            'end_norm_gev_inv':float(np.linalg.norm(end)),
            'relative_change':float(np.linalg.norm(end-initial)/max(1e-300,np.linalg.norm(initial))),
            'nfev':int(sol.nfev),
            'anomalous_dimension_derived_by_this_module':False,
            'canonical_C_ijab_normalization_certified':False,
            'physical_eft1_wilson_rge_certified':False,
            'scalar_threshold_matching_performed':False}


# Canonical master tensor evolution
# Reference tensor contractions and the legacy quartic-only evolution.
#
# The unstarred crossed formula is not verified for general complex inputs.
# The numerical solver uses this evolution only with zero gauge and Yukawa
# vertices. The restricted light flow has its own checked implementation.
from dataclasses import dataclass
from math import log, pi
from typing import Any, Mapping, Sequence

import numpy as np
from Numerical.running.IVP import integrate_log_ivp as solve_ivp



def interval(log_scales, t):
    """Return the bracketing index and raw weight on an ascending grid."""
    i = int(np.searchsorted(log_scales, t, side="right")) - 1
    i = min(max(i, 0), len(log_scales) - 2)
    return i, (t - log_scales[i]) / (log_scales[i + 1] - log_scales[i])



@dataclass(frozen=True)
class TensorBasis:
    nf: int
    ns: int
    leptons: tuple[tuple[int, int], ...]  # 0-based (nu,charged), 3 generations
    higgs: tuple[int, int, int, int]       # 0-based (Re+, Im+, Re0, Im0)

    def __post_init__(self):
        if self.nf < 6 or self.ns < 4 or len(self.leptons) != 3 or len(self.higgs) != 4:
            raise ValueError("Require 3-generation leptons and four Higgs real components")
        fi = [x for pair in self.leptons for x in pair]
        if len(set(fi)) != 6 or not all(0 <= x < self.nf for x in fi):
            raise ValueError("Invalid lepton component map")
        if len(set(self.higgs)) != 4 or not all(0 <= x < self.ns for x in self.higgs):
            raise ValueError("Invalid Higgs component map")

    @property
    def independent_size(self):
        return (self.nf * (self.nf + 1)//2) * (self.ns * (self.ns + 1)//2)


class SymmetricCoordinates:
    """Complete, not lepton-truncated, separate-pair-symmetric coordinates."""
    def __init__(self, basis: TensorBasis):
        self.basis = basis
        self.fi, self.fj = np.triu_indices(basis.nf)
        self.sa, self.sb = np.triu_indices(basis.ns)
        self.shape = (len(self.fi), len(self.sa))
        self.size = int(np.prod(self.shape))

    def pack(self, c: np.ndarray) -> np.ndarray:
        return np.asarray(c)[self.fi[:, None], self.fj[:, None],
                             self.sa[None, :], self.sb[None, :]].reshape(-1)

    def unpack(self, z: np.ndarray) -> np.ndarray:
        mat = np.asarray(z, dtype=np.complex128).reshape(self.shape)
        n, s = self.basis.nf, self.basis.ns
        result = np.zeros((n, n, s, s), dtype=np.complex128)
        for f, j in ((self.fi, self.fj), (self.fj, self.fi)):
            for a, b in ((self.sa, self.sb), (self.sb, self.sa)):
                result[f[:, None], j[:, None], a[None, :], b[None, :]] = mat
        return result

    def labels(self) -> np.ndarray:
        f, j = np.repeat(self.fi, len(self.sa)), np.repeat(self.fj, len(self.sa))
        a, b = np.tile(self.sa, len(self.fi)), np.tile(self.sb, len(self.fi))
        return np.stack((f, j, a, b), axis=1).astype(np.int32) + 1


def symmetry_residual(c: np.ndarray) -> float:
    denom = max(float(np.max(np.abs(c))), 1e-300)
    return float(max(np.max(np.abs(c-c.swapaxes(0, 1))),
                     np.max(np.abs(c-c.swapaxes(2, 3)))) / denom)


def gauge_ward_residual(c: np.ndarray, t: np.ndarray, theta: np.ndarray) -> float:
    """Infinitesimal gauge-invariance residual for C_ijab in master basis.

    Gauge action on the four fields is t^T on each Weyl index and theta^T
    on each real-scalar index. Returns relative max-norm residual.
    """
    variation = (np.einsum("ki,kjab->ijab",t,c,optimize=True)
                 + np.einsum("kj,ikab->ijab",t,c,optimize=True)
                 + np.einsum("ca,ijcb->ijab",theta,c,optimize=True)
                 + np.einsum("cb,ijac->ijab",theta,c,optimize=True))
    return float(np.max(np.abs(variation))/max(np.max(np.abs(c)),1e-300))


def c5_projection(c: np.ndarray, basis: TensorBasis) -> np.ndarray:
    """4 C[nu_i,nu_j,ReH0,ReH0], NOT final scalar-matched SMEFT C5."""
    nu = [p[0] for p in basis.leptons]
    h = basis.higgs[2]
    return 4*c[np.ix_(nu, nu, [h], [h])][:, :, 0, 0]


def _encode(z: np.ndarray) -> dict:
    return {"real": np.asarray(z).real.tolist(), "imag": np.asarray(z).imag.tolist()}


def interpolate(samples: Sequence[Couplings], log_scales: np.ndarray, t: float) -> Couplings:
    if len(samples) < 2 or len(samples) != len(log_scales):
        raise ValueError("Require matching coupling samples and scales")
    i, w = interval(log_scales, t)
    return _blend(samples[i], samples[i+1], w, check=True)


def _blend(a, b, weight, *, check=False):
    if check:
        check_gauge_basis(a.gauge, b.gauge)
    w = float(np.clip(weight, 0, 1))
    gauge = tuple(((1-w)*ga+w*gb, pairs)
                  for (ga, pairs), (gb, _) in zip(a.gauge, b.gauge))
    return Couplings((1-w)*a.yukawa+w*b.yukawa,
                     (1-w)*a.quartic+w*b.quartic, gauge)


def evolve(basis: TensorBasis, initial: np.ndarray, mu_f: float, mu_s: float,
           sample_scales: Sequence[float], samples: Sequence[Couplings], *,
           points: int = 11, rtol: float = 1e-8, atol: float = 1e-18,
           method: str = "DOP853",
           beta_mode: str = "source_v1_unstarred") -> dict:
    """Run the complete ODE with log(mu)-interpolated running Y,lambda,g.

    Trajectory is complete in unique symmetric coordinates, not sparse support.
    The returned coordinate vector plus coordinates() reconstructs all C_ijab.
    """
    # All three existing conventions remain explicitly uncertified as full
    # physical EFT1 anomalous dimensions. No automatic mode selection.
    modes = {"source_v1_unstarred": master_beta,
             "ward_covariant_candidate": candidate_beta,
             "fonseca_eq22_six_term": six_term_beta}
    if beta_mode not in modes:
        raise ValueError("Unknown beta_mode: " + ", ".join(modes))
    evaluate_beta = modes[beta_mode]
    scales = np.asarray(sample_scales, dtype=float)
    if not np.isfinite(scales).all() or not np.isfinite([mu_f, mu_s]).all():
        raise ValueError("Nonfinite threshold or sample")
    if not 0 < mu_s < mu_f or not 2 <= points <= 201:
        raise ValueError("Require 0 < mu_S < mu_F and 2..201 points")
    if (scales.ndim != 1 or len(samples) != len(scales) or len(scales) < 2
            or np.any(scales <= 0) or np.any(np.diff(scales) <= 0)):
        raise ValueError("At least two strictly ascending running-coupling samples required")
    if scales[0] > mu_s*(1+1e-12) or scales[-1] < mu_f*(1-1e-12):
        raise ValueError("Coupling samples must bracket both thresholds")
    for s in samples:
        check_gauge_basis(samples[0].gauge, s.gauge)
        if np.shape(s.yukawa) != (basis.nf,basis.nf,basis.ns):
            raise ValueError("Couplings do not cover the *full* EFT1 fermion basis")
    coords = SymmetricCoordinates(basis)
    initial = np.asarray(initial, dtype=complex)
    if initial.shape != (basis.nf,basis.nf,basis.ns,basis.ns):
        raise ValueError("Canonical boundary must contain entire tensor")
    if symmetry_residual(initial) > 1e-11:
        raise ValueError("Canonical boundary lacks separate pair symmetries")
    z0 = coords.pack(_finite(initial, "initial"))
    t0, t1, x = log(mu_f), log(mu_s), np.log(scales)

    def couplings_at(t):
        i, w = interval(x, t)
        return _blend(samples[i], samples[i+1], w)

    def rhs(t, z):
        c = coords.unpack(z)
        cb = couplings_at(t)
        return LOOP*coords.pack(total_beta(evaluate_beta(c, cb)))

    # Solve exactly up to every interpolation knot. An adaptive solver that
    # crosses a kink in dY/dln(mu), d(lambda)/dln(mu), etc. can otherwise
    # produce step-size-dependent source-recomposition errors.
    ts = np.linspace(t0,t1,points)
    knots = [t0]+[float(q) for q in x if t1 < q < t0][::-1]+[t1]
    if np.any(np.diff(knots) >= 0):
        raise ValueError("Coupling interpolation knots must be descending")
    trajectory = np.empty((points,coords.size),dtype=complex)
    filled = np.zeros(points,dtype=bool)
    zz = z0.copy()
    evaluations=0
    messages=[]
    for upper,lower in zip(knots[:-1],knots[1:]):
        mask = (ts <= upper+1e-12) & (ts >= lower-1e-12) & (~filled)
        selected = np.flatnonzero(mask)
        requested = ts[selected].tolist()
        # A final lower-knot evaluation is essential even when no output
        # time lies in the current interpolation interval.
        if not requested or abs(requested[-1]-lower)>1e-12:
            requested.append(lower)
        requested = [min(upper,max(lower,float(q))) for q in requested]
        requested = sorted(set(requested),reverse=True)
        sub = solve_ivp(rhs,(upper,lower),zz,t_eval=requested,
                        rtol=rtol,atol=atol,method=method)
        if not sub.success or not np.isfinite(sub.y).all():
            raise RuntimeError("Seven-term Wilson ODE failed: " + sub.message)
        zz = sub.y[:,-1].copy()
        evaluations += sub.nfev
        messages.append(sub.message)
        for idx in selected:
            hits = np.flatnonzero(np.abs(sub.t-ts[idx])<1e-11)
            if len(hits)!=1:
                raise RuntimeError("Requested output sample was not integrated")
            trajectory[idx] = sub.y[:,hits[0]]
            filled[idx] = True
    if not np.all(filled):
        raise RuntimeError("Internal trajectory grid incomplete")
    _finite(trajectory, "trajectory")
    end = coords.unpack(trajectory[-1])
    terms0 = evaluate_beta(initial, couplings_at(t0))
    terms1 = evaluate_beta(end, couplings_at(t1))
    linear = initial + LOOP*(t1-t0)*total_beta(terms0)
    projections, norms, symmetry = [], [], []
    for t, z in zip(ts, trajectory):
        c = coords.unpack(z)
        terms = evaluate_beta(c, couplings_at(t))
        projections.append({name: _encode(c5_projection(terms[name], basis)) for name in TERMS} |
                           {"total": _encode(c5_projection(total_beta(terms), basis)),
                            "induced_LLHH": _encode(c5_projection(c, basis))})
        norms.append({name: float(np.linalg.norm(terms[name])) for name in TERMS} |
                     {"total": float(np.linalg.norm(total_beta(terms)))})
        symmetry.append(symmetry_residual(total_beta(terms)))
    zero_start = np.flatnonzero(z0 == 0)
    threshold = max(float(np.max(np.abs(z0))), 1e-300)*1e-10
    generated = zero_start[np.abs(trajectory[-1,zero_start]) > threshold]
    order = generated[np.argsort(-np.abs(trajectory[-1, generated]))]
    labels = coords.labels()
    return {
        "beta_mode": beta_mode,
        "beta_physics_certified": False,
        "anti_linear_term_names": ([TERMS[3], TERMS[4]] if beta_mode == "ward_covariant_candidate"
                                   else [TERMS[4]]),
        "basis": basis, "coordinates": labels, "scales_gev": np.exp(ts),
        "trajectory": trajectory, "initial": initial, "final": end,
        "beta_initial": terms0, "beta_final": terms1,
        "projections": projections, "norms": norms,
        "symmetry_residuals": symmetry, "solver": {
            "method": method, "rtol": rtol, "atol": atol, "nfev": int(evaluations),
            "interpolation_segments":len(knots)-1,
            "success": True, "message": "; ".join(messages)},
        "mu_F_gev": float(mu_f), "mu_S_gev": float(mu_s),
        "fixed_order_full": linear,
        "fixed_order_difference_relative": float(np.linalg.norm(end-linear) /
                   max(np.linalg.norm(initial), 1e-300)),
        "generated_indices": generated, "generated_sorted": order,
        "generated_threshold": threshold,
        "initial_support_count": int(np.count_nonzero(z0)),
    }


# Restricted light Wilson evolution
from Numerical.running.Cartesian import scalar_indices, eft1_gauge_shifts, matrix
def light_flow(model,tree,initial,q,cfg,mf,ms,at=None,strict_initial=None, *, strict_reference="MS"):
    """Run light inputs up from MS, then transport Wilson coefficients down."""
    from Numerical.running.IVP import integrate_log_ivp as solve_ivp
    from Numerical.running.SMEFT import (
        SMWeinbergInitialConditions, _pack, _unpack, _beta)
    sm = cfg['sm_at_ms']
    state = SMWeinbergInitialConditions(
        *(float(sm[k]) for k in ('gY','g2','g3','lambdaH')),
        *(matrix(cfg[k],(3,3)) for k in ('ye','yu','yd')),np.zeros((3,3),complex))
    by,b2 = eft1_gauge_shifts(model)
    loop = 16*np.pi**2
    # V = lambdaH (H†H)^2/2. Three heavy-pair channels in beta_0000.
    portal_sq = np.sum(q[0,0,4:,4:]**2)
    def background(t,z):
        dz = _beta(t,z)
        dz[0] += by*z[0]**3/loop
        dz[1] += b2*z[1]**3/loop
        dz[3] += portal_sq/loop
        return dz
    low,high = np.log([ms,mf])
    if at is None:
        bg = solve_ivp(background,(low,high),_pack(state),method='DOP853',
                       dense_output=True,rtol=1e-10,atol=1e-14)
        if not bg.success:
            raise RuntimeError(bg.message)
        at = lambda t: (bg.sol(t),q)
    top = at(high)[0]
    def rhs(t,z):
        zsm,qt = at(t)
        gy,g2,_,lh,ye,yu,yd,_ = _unpack(zsm)
        return light_beta(z.reshape(tree.shape),qt,model,gy,g2,lh,ye,yu,yd).ravel()/loop
    sol = solve_ivp(rhs,(high,low),initial.ravel(),method='DOP853',rtol=1e-10,
                    atol=max(1e-100,np.max(abs(initial))*1e-17))
    if not sol.success:
        raise RuntimeError(sol.message)
    # Fixed-order background is explicitly chosen; reference changes differ
    # by higher-loop effects. Legacy light-only inputs keep their MF beta.
    if strict_reference not in ('MF','MS'):
        raise ValueError('Unknown strict background reference')
    strict = (initial if strict_initial is None else strict_initial)+(low-high)*rhs(
        high if strict_initial is None or strict_reference=='MF' else low,tree.ravel()).reshape(tree.shape)
    return dict(final=sol.y[:,-1].reshape(tree.shape),fixed_order_full=strict,
                solver=dict(method='DOP853',nfev=sol.nfev,delta_bY=by,delta_b2=b2,
                            gY_MF=float(top[0]),g2_MF=float(top[1]),
                            lambdaH_MF=float(top[3])))
