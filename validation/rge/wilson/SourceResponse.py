"""Source-resolved, normalization-*free* LLSS -> LLHH quartic kernel.

Read the actual Chat-1 16-model provisional F-tree LLSS release, without
assigning GammaCC/Weyl normalization or constructing an uncertified quartic.

For master convention V=lambda_abcd phi_a phi_b phi_c phi_d /4!, and
L5=C_ijab psi_i psi_j phi_a phi_b + hc, the scalar-pair contribution is
  (16 pi^2) d C[nu_p,nu_q,r,r]/d ln(mu) = sum_ab lambda[r,r,a,b] C[nu_p,nu_q,a,b].
Consequently its *conditional* C5 pivot is
  beta_C5[p,q] = sum_{a<=b} K[p,q,a,b] lambda[r,r,a,b],
  K[p,q,a,b] = 4 (2-delta_ab) C[nu_p,nu_q,a,b].

All K entries use *provisional* source coefficients: their common unknown
Matchete GammaCC -> Weyl factor/sign multiplies the entire kernel.  The
result is NOT an independently Weinberg-projected physical anomalous dimension:
there is no quartic tensor supplied and the complete SU(2) Ward orbit cannot
be checked.  No scalar matching, additional operator classes or physical C5
are inferred.  This is a diagnostic/handoff, not a certified numerical C5.
"""
from __future__ import annotations
import sys as _v59_sys

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

from hashlib import sha256
from math import isfinite
from math import log
from math import pi
from math import sqrt
from pathlib import Path
from typing import Any
from typing import Mapping
import json
import numpy as np
import argparse
import sys


from collections import defaultdict
from hashlib import sha256
from math import isfinite
from pathlib import Path
from typing import Any, Mapping
import json

import numpy as np

MODELS = tuple(f"{family}_{a:+d}" for family, alphas in {
    "A": (-4, -2, 0), "B": (-3, -1, 1), "C": (-3, -1, 1),
    "D": (-2, 0, 2), "E": (-4, -2, 0, 2),
}.items() for a in alphas)
SOURCE_FORMAT = "t3-lo-fermion-boundary-source-resolved-provisional-v1"
RESULT_FORMAT = "t3-eft1-conditional-quartic-pivot-kernel-v1"
EXPECTED_INDEX_ORDER = ["lepton_su2_i", "lepton_flavour_p", "lepton_su2_j",
                        "lepton_flavour_q", "real_scalar_a", "real_scalar_b"]


class SourceKernelError(ValueError):
    pass


def tag(model: str) -> str:
    if model not in MODELS:
        raise SourceKernelError(f"Unknown T3 model {model!r}")
    return model.replace("+", "p").replace("-", "m")


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise SourceKernelError(message)


def _orbit(k: tuple[int, ...]) -> set[tuple[int, ...]]:
    i, p, j, q, a, b = k
    return {(i, p, j, q, a, b), (j, q, i, p, a, b),
            (i, p, j, q, b, a), (j, q, i, p, b, a)}


def _parse_coordinates(rows: Any, ns: int, label: str) -> dict[tuple[int, ...], complex]:
    _require(isinstance(rows, list), f"{label}: expected coordinate list")
    assigned: dict[tuple[int, ...], complex] = {}
    independent = set()
    for n, row in enumerate(rows):
        _require(isinstance(row, dict), f"{label}[{n}]: expected object")
        raw = row.get("coordinate")
        _require(isinstance(raw, list) and len(raw) == 6 and
                 all(type(v) is int for v in raw), f"{label}[{n}]: invalid coordinate")
        k = tuple(raw)
        i, p, j, q, a, b = k
        _require(i in (1, 2) and j in (1, 2) and
                 1 <= p <= 3 and 1 <= q <= 3 and 5 <= a <= ns and 5 <= b <= ns,
                 f"{label}[{n}]: out-of-bounds or non-LLSS coordinate {k}")
        orbit = _orbit(k)
        _require(k == min(orbit), f"{label}[{n}]: noncanonical orbit representative")
        _require(row.get("orbit_size") == len(orbit),
                 f"{label}[{n}]: wrong orbit multiplicity")
        _require(k not in independent, f"{label}[{n}]: duplicate independent representative")
        independent.add(k)
        try:
            z = complex(float(row["coefficient_real"]), float(row["coefficient_imag"]))
        except (TypeError, ValueError, KeyError, OverflowError) as exc:
            raise SourceKernelError(f"{label}[{n}]: invalid complex coefficient") from exc
        _require(isfinite(z.real) and isfinite(z.imag), f"{label}[{n}]: nonfinite coefficient")
        for member in orbit:
            _require(member not in assigned, f"{label}[{n}]: overlapping representative orbit")
            assigned[member] = z
    return assigned


def _matrix(z: np.ndarray) -> dict[str, list]:
    return {"real": z.real.tolist(), "imag": z.imag.tolist()}


def _combine(sources: list[dict[tuple[int, ...], complex]]) -> dict[tuple[int, ...], complex]:
    total = defaultdict(complex)
    for source in sources:
        for k, v in source.items():
            total[k] += v
    return dict(total)


def _compare(actual: Mapping, expected: Mapping, label: str) -> None:
    keys = set(actual) | set(expected)
    for k in keys:
        x, y = actual.get(k, 0j), expected.get(k, 0j)
        if not np.isclose(x, y, rtol=1e-9, atol=5e-26):
            raise SourceKernelError(f"{label}: independent sum mismatch at {k}: {x} != {y}")


def _make_kernels(source: Mapping[tuple[int, ...], complex], ns: int) -> list[dict]:
    """Each entry is a separate 3x3 coefficient multiplying lambda[H0R,H0R,a,b]."""
    out = []
    for a in range(5, ns + 1):
        for b in range(a, ns + 1):
            z = np.zeros((3, 3), dtype=complex)
            for p in range(1, 4):
                for q in range(1, 4):
                    z[p - 1, q - 1] = 4 * (1 if a == b else 2) * source.get((1,p,1,q,a,b), 0j)
            _require(np.allclose(z, z.T, rtol=1e-12, atol=1e-27),
                     f"Kernel for real-scalar pair ({a},{b}) is not flavour symmetric")
            if np.any(z):
                out.append({"heavy_scalar_pair_one_based": [a, b],
                            "multiplicity_in_ordered_ab_sum": 1 if a == b else 2,
                            "indeterminate_quartic": f"lambda_[H0R,H0R,{a},{b}]",
                            "conditional_beta_C5_per_unit_quartic": _matrix(z)})
    return out


def kernel_for_boundary(payload: Mapping[str, Any], *, source_sha256: str | None = None) -> dict:
    """No normalization or scalar couplings are introduced. Never labels result certified."""
    _require(isinstance(payload, Mapping) and payload.get("format") == SOURCE_FORMAT,
             "Requires Chat 1's source-resolved *provisional* boundary format")
    model = payload.get("model")
    tag(model)  # validates known model
    _require(payload.get("status") == "NumericalLLSSBySourceVerified_SpinorNormalizationOpen",
             f"{model}: unexpected source verification status")
    _require(payload.get("units") == "GeV^-1" and payload.get("index_base") == 1 and
             payload.get("index_order") == EXPECTED_INDEX_ORDER,
             f"{model}: changed index/units convention")
    spinor = payload.get("spinor_normalization", {})
    _require(isinstance(spinor, dict) and spinor.get("certified") is False and
             spinor.get("gamma_cc_to_master_weyl_factor") is None and
             spinor.get("gamma_cc_to_master_weyl_sign") is None and
             spinor.get("do_not_use_as_physical_master_wilson_boundary") is True,
             f"{model}: source normalization flags changed; inspect new release")
    completeness = payload.get("completeness", {})
    _require(completeness.get("F_tree_LLSS_included") is True and
             completeness.get("distinct_PL_sources_retained") is True and
             completeness.get("PR_Hermitian_conjugate_not_double_counted") is True and
             completeness.get("complete_physical_leading_one_loop_neutrino_mass_certified") is False,
             f"{model}: unexpected F-first completeness metadata")
    ns = payload.get("real_scalar_dimension")
    _require(type(ns) is int and 5 <= ns <= 64, f"{model}: invalid scalar dimension")
    _require(isinstance(payload.get("scalar_field_offsets_one_based"), dict) and
             isinstance(payload.get("scalar_field_complex_dimensions"), dict),
             f"{model}: missing scalar component layout")
    mu_f = payload.get("mu_F_gev")
    _require(isinstance(mu_f, (float, int)) and isfinite(mu_f) and mu_f > 0,
             f"{model}: invalid mu_F")
    raw_sources = payload.get("sources")
    _require(isinstance(raw_sources, list) and len(raw_sources) > 0,
             f"{model}: no F-tree sources")
    ids = set()
    source_maps: list[dict[tuple[int, ...], complex]] = []
    per_source = []
    for index, item in enumerate(raw_sources):
        _require(isinstance(item, dict) and
                 type(item.get("matchete_source_index")) is int and
                 item["matchete_source_index"] > 0 and
                 item["matchete_source_index"] not in ids and
                 item.get("native_chirality") == "PL",
                 f"{model}: invalid/duplicate PL source {index}")
        source_id = item["matchete_source_index"]
        ids.add(source_id)
        coords = _parse_coordinates(item.get("independent_symmetric_coordinates"), ns,
                                    f"{model}/source_{source_id}")
        if item.get("zero_at_this_benchmark") is True:
            _require(not coords, f"{model}/source_{source_id}: zero source has nonzero tensor")
        source_maps.append(coords)
        per_source.append({"matchete_source_index": source_id,
                           "zero_at_this_benchmark": not bool(coords),
                           "component_coordinate_count": len(coords),
                           "kernel_channels": _make_kernels(coords, ns)})
    total = _combine(source_maps)
    aggregate = _parse_coordinates(payload.get("summed_independent_symmetric_coordinates"),
                                   ns, f"{model}/source_sum")
    _compare(total, aggregate, f"{model}: all-F-PL source sum")
    by_pair = _make_kernels(total, ns)
    # Verify linearity using the actual complete flavour matrices for each pair.
    for pair in by_pair:
        key = pair["heavy_scalar_pair_one_based"]
        subtotal = np.zeros((3, 3), dtype=complex)
        for source in per_source:
            match = next((r for r in source["kernel_channels"]
                          if r["heavy_scalar_pair_one_based"] == key), None)
            if match is not None:
                subtotal += np.array(match["conditional_beta_C5_per_unit_quartic"]["real"]) + 1j * np.array(match["conditional_beta_C5_per_unit_quartic"]["imag"])
        target = np.array(pair["conditional_beta_C5_per_unit_quartic"]["real"]) + 1j * np.array(pair["conditional_beta_C5_per_unit_quartic"]["imag"])
        if not np.allclose(subtotal, target, rtol=1e-9, atol=5e-26):
            raise SourceKernelError(f"{model}: source-resolved scalar-pair mixing fails recomposition for pair {key}")
    return {
        "format": RESULT_FORMAT, "model": model,
        "status": "ProvisionalLinearQuarticKernel_NotPhysicalC5",
        "units": "GeV^-1 per unit dimensionless quartic, before loop factor",
        "mu_F_gev": float(mu_f), "source_boundary_sha256": source_sha256,
        "real_scalar_dimension": ns,
        "H0R_real_scalar_index_one_based": 3,
        "per_source": per_source,
        "summed_kernel_channels": by_pair,
        "source_count": len(per_source),
        "distinct_nonzero_quartic_pairs": len(by_pair),
        "conditional_beta_formula": "beta_C5_16pi2 = SUM_(a<=b) K[a,b] * lambda_[H0R,H0R,a,b] * N_GammaCC_to_Weyl",
        "conditional_delta_formula": "delta_C5_log = beta_C5_16pi2 * ln(mu_S/mu_F)/(16*pi^2)",
        "physical_normalization": {"certified": False, "N_GammaCC_to_Weyl": None},
        "quartic_component_couplings": "UNSUPPLIED - no numerical C5 is computed",
        "full_weinberg_SU2_Ward_check": "NOT POSSIBLE without full lambda_[H_A,H_B,a,b] tensor",
        "other_dim5_operator_classes": "NOT AUDITED - no physical completeness assertion",
        "finite_joint_scalar_matching": "NOT INCLUDED",
        "provenance": {
            "source_format": SOURCE_FORMAT,
            "chiral_sources": "PL only, no PR Hermitian conjugate added",
            "orbit_symmetrization": "distinct members only; no post-symmetry extra factor",
            "normalization_status": "the mathematical 4*(2-delta_ab) is canonical; unknown Matchete-to-Weyl factor remains external",
        },
    }


def load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def file_digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


# FullSU2SourceResponse reference
FORMAT = 't3-eft1-full-su2-source-response-v1'
QUARTIC_FORMAT = 't3-eft1-diagnostic-hhss-quartic-v1'
LOOP = 1.0 / (16.0 * pi**2)


def fullsu2_source_response_digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def _response_require(ok: bool, detail: str) -> None:
    if not ok:
        raise SourceKernelError(detail)


def _encoded(a: np.ndarray) -> dict[str, list]:
    z = np.asarray(a, dtype=complex)
    return {'real': z.real.tolist(), 'imag': z.imag.tolist()}


def _pair_blocks(coordinates: Mapping[tuple[int, ...], complex]
                 ) -> dict[tuple[int, int], np.ndarray]:
    """One heavy scalar unordered pair -> C[p,q,i,j], no orbit double counting."""
    out: dict[tuple[int, int], np.ndarray] = {}
    for (i,p,j,q,a,b), value in coordinates.items():
        if a > b:
            continue
        key = (a,b)
        block = out.setdefault(key, np.zeros((3,3,2,2), dtype=complex))
        block[p-1,q-1,i-1,j-1] = value
    for pair, block in out.items():
        _response_require(np.array_equal(block, block.transpose(1,0,3,2)),
                 f'Lepton/flavour simultaneous exchange fails for pair {pair}')
    return out


def read_source_blocks(boundary: Mapping[str, Any]) -> tuple[list[tuple[int,dict]], int]:
    """Validate independently against the source-summed polynomial first."""
    validated = kernel_for_boundary(boundary)
    ns = int(validated['real_scalar_dimension'])
    result = []
    sums={}
    absolute_scale={}
    for term in boundary['sources']:
        source_id = term['matchete_source_index']
        entries = _parse_coordinates(term['independent_symmetric_coordinates'],
                                     ns, f'source_{source_id}')
        for key,z in entries.items():
            sums[key]=sums.get(key,0j)+z
            absolute_scale[key]=absolute_scale.get(key,0.0)+abs(z)
        result.append((source_id, _pair_blocks(entries)))
    reference=_parse_coordinates(boundary['summed_independent_symmetric_coordinates'],
                                 ns,'full_su2_source_sum')
    for key in set(sums)|set(reference):
        lhs=sums.get(key,0j)
        rhs=reference.get(key,0j)
        # No fixed absolute floor: do not erase numerically suppressed sources.
        scale=max(absolute_scale.get(key,0.0),abs(rhs),1e-300)
        _response_require(abs(lhs-rhs)<=1e-10*scale,
                 f'Precision-sensitive source recomposition failed at {key}')
    return result, ns


def weinberg_template() -> np.ndarray:
    """Shape (2,2,4,4); C5=1 gives C[nu nu H0R H0R]=1/4."""
    z = np.zeros((2,4), complex)
    z[0,2], z[0,3] = 1/sqrt(2), 1j/sqrt(2)
    z[1,0], z[1,1] = -1/sqrt(2), -1j/sqrt(2)
    t = (np.einsum('ia,jb->ijab', z, z) +
         np.einsum('ib,ja->ijab', z, z))/4.0
    _response_require(abs(t[0,0,2,2]-.25)<1e-14, 'Internal Weinberg normalization error')
    _response_require(np.allclose(t, t.transpose(1,0,2,3)), 'Lepton Ward template asymmetry')
    _response_require(np.allclose(t, t.transpose(0,1,3,2)), 'Higgs Ward template asymmetry')
    return t


def project_weinberg(beta: np.ndarray, *, atol: float = 1e-300,
                     rtol: float = 1e-8) -> dict:
    """Return projection and residual; only the full tensor can certify a Ward test.

    beta shape: (3,3,2,2,4,4), already symmetric in (p,i)<->(q,j)
    and A<->B. The coefficient of T_ijAB is the Weinberg C5 in *this*
    master polynomial convention (GammaCC still external/unknown).
    """
    beta = np.asarray(beta, complex)
    _response_require(beta.shape == (3,3,2,2,4,4) and np.isfinite(beta).all(),
             'Expected finite complex beta[p,q,i,j,H_A,H_B]')
    t = weinberg_template()
    norm = float(np.vdot(t,t).real)
    projected = np.einsum('ijab,pqijab->pq', t.conj(), beta)/norm
    residual = beta - np.einsum('pq,ijab->pqijab', projected, t)
    pivot = 4*beta[:,:,0,0,2,2]
    resid_abs = float(np.linalg.norm(residual))
    beta_norm = float(np.linalg.norm(beta))
    resid_rel = resid_abs/max(beta_norm,1e-300) if beta_norm > 0 else 0.0
    pivot_error = float(np.linalg.norm(pivot-projected))
    # No physical validation follows just from this diagnostic check.
    return {
        'projected_C5_beta_16pi2_per_NGamma': _encoded(projected),
        'neutrino_H0R_pivot_beta_16pi2_per_NGamma': _encoded(pivot),
        'weinberg_residual_abs': resid_abs,
        'weinberg_residual_relative': resid_rel,
        'pivot_vs_projection_abs': pivot_error,
        'SU2_Ward_tensor_algebra_pass': bool(resid_abs <= atol + rtol*beta_norm),
        'C5_flavour_symmetric': bool(np.linalg.norm(projected-projected.T) <=
            1e-11*max(float(np.linalg.norm(projected)),1e-300)),
    }


def read_diagnostic_quartic_channels(payload: Mapping[str, Any], boundary: Mapping,
                                     source_sha: str
                                     ) -> tuple[list[tuple[str,np.ndarray]],dict]:
    """Validate labelled independent quartic channels and build symmetric tensors.

    A model can have *distinct* quartic vertices contributing to the same hhss
    real-component entry; those channels are summed, never overwritten. Within
    a single channel, duplicate symmetry permutations must agree exactly.
    """
    ns = int(boundary['real_scalar_dimension'])
    _response_require(payload.get('format') == QUARTIC_FORMAT and
             payload.get('model') == boundary['model'] and
             payload.get('authority') == 'diagnostic_only',
             'Expected model-matching diagnostic-only hhss quartic input')
    _response_require(payload.get('source_boundary_sha256') == source_sha,
             'Quartic input must bind to exact fermion-boundary SHA256')
    try:
        scale = float(payload['mu_F_gev'])
    except (KeyError, TypeError, ValueError) as e:
        raise SourceKernelError('Quartic input missing mu_F_gev') from e
    _response_require(isfinite(scale) and scale == float(boundary['mu_F_gev']),
             'Quartic input scale disagrees with source boundary')
    _response_require(payload.get('coverage') in ('partial_diagnostic', 'all_hhss_uncertified'),
             'Explicit partial/full-uncertified quartic coverage required')
    if 'quartic_terms' in payload:
        _response_require('quartic_components' not in payload,
                 'Supply either quartic_terms or quartic_components, never both')
        terms=payload['quartic_terms']
    else:
        terms=[{'label':'unlabelled_diagnostic',
                'components':payload.get('quartic_components')}]
    _response_require(isinstance(terms,list) and len(terms)>0,
             'Must provide at least one explicit quartic term')
    channels=[]
    labels=set()
    component_count=0
    for t,entry in enumerate(terms):
        _response_require(isinstance(entry,dict),f'Quartic term {t} must be a mapping')
        label=entry.get('label')
        _response_require(isinstance(label,str) and label.strip() and label not in labels,
                 f'Quartic term {t} has empty/duplicate label')
        labels.add(label)
        rows=entry.get('components')
        _response_require(isinstance(rows,list), f'{label}: components must be a list')
        four=np.zeros((4,4,ns-4,ns-4),float)
        used: dict[tuple[int,int,int,int],float]={}
        for n,row in enumerate(rows):
            _response_require(isinstance(row,dict),f'{label}: quartic row {n} malformed')
            inds=row.get('indices')
            _response_require(isinstance(inds,list) and len(inds)==4 and all(type(x) is int for x in inds),
                     f'{label}: quartic row {n} must have four 1-based integer indices')
            _response_require(sum(1 <= x <= 4 for x in inds)==2 and
                     sum(5 <= x <= ns for x in inds)==2,
                     f'{label}: quartic row {n} must have exactly two H and two heavy legs')
            h=sorted(x for x in inds if x<=4)
            heavy=sorted(x for x in inds if x>4)
            key=(*h,*heavy)
            raw=row.get('value')
            _response_require(type(raw) in (float,int) and isfinite(raw),
                     f'{label}: quartic row {n} must be finite real (real-scalar potential)')
            value=float(raw)
            if key in used:
                _response_require(value==used[key],f'{label}: conflicting quartic orbit at {key}')
            used[key]=value
            for A,B in ((h[0],h[1]),(h[1],h[0])):
                for a,b in ((heavy[0],heavy[1]),(heavy[1],heavy[0])):
                    four[A-1,B-1,a-5,b-5]=value
        component_count+=len(used)
        channels.append((label,four))
    return channels,{'entry_count':component_count,
                     'quartic_channel_count':len(channels),
                     'quartic_channel_labels':[label for label,_ in channels],
                     'coverage':payload['coverage'],'certified':False,
                     'quartic_real_potential_convention':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!'}


def read_diagnostic_quartic(payload: Mapping[str, Any], boundary: Mapping,
                            source_sha: str) -> tuple[np.ndarray, dict]:
    """Summed tensor convenience adapter; labelled channels remain available."""
    channels,metadata=read_diagnostic_quartic_channels(payload,boundary,source_sha)
    total=sum((tensor for _,tensor in channels),
              np.zeros_like(channels[0][1]))
    return total,metadata

def _contract_pair(block: np.ndarray, lam: np.ndarray, a: int, b: int
                   ) -> np.ndarray:
    """Contract one source + one unordered pair -> [p,q,i,j,H_A,H_B]."""
    multiplicity = 1 if a==b else 2
    return multiplicity*np.einsum('pqij,AB->pqijAB',block,lam[:,:,a-5,b-5])


def fullsu2_source_response_run_diagnostic(boundary: Mapping[str, Any], *, source_sha256: str,
                   quartic: Mapping[str, Any] | None = None,
                   mu_s_gev: float | None = None,
                   include_pair_matrices: bool = True) -> dict:
    """Source-resolved conditional response; never promote a formal input to certified.

    When quartic=None, write factorised SU(2) source blocks, not a numerical beta.
    With a diagnostic quartic, give every source/pair beta and its full SU(2)
    Ward residual as well as the sum. N_Gamma remains unknown and external.
    """
    if boundary.get('format') != SOURCE_FORMAT:
        raise SourceKernelError('Not the accepted provisional fermion-first source')
    blocks, ns = read_source_blocks(boundary)
    mu_f = float(boundary['mu_F_gev'])
    if mu_s_gev is not None:
        try:
            mu_s_gev=float(mu_s_gev)
        except (TypeError,ValueError,OverflowError) as e:
            raise SourceKernelError('mu_S is not a finite positive scale') from e
        _response_require(isfinite(mu_s_gev) and 0 < mu_s_gev < mu_f,
                 'Require 0 < mu_S < mu_F')
    output = {
        'format': FORMAT,
        'model': boundary['model'],
        'status': 'SourceFactorisedFullSU2_NoQuartic' if quartic is None
                  else 'DiagnosticFullSU2Quartic_NotPhysicalC5',
        'source_boundary_sha256':source_sha256,
        'mu_F_gev':mu_f, 'mu_S_gev':mu_s_gev,
        'source_count':len(blocks),
        'N_GammaCC_to_Weyl':None,
        'absolute_spinor_normalization_certified':False,
        'physical_C5_computed':False,
        'complete_one_loop_operator_inventory_certified':False,
        'one_loop_fermion_hard_matching_included':False,
        'finite_joint_scalar_matching_included':False,
        'full_su2_contraction_convention':'beta[p,q,i,j,H_A,H_B] = sum_{a<=b}(2-delta_ab)*lambda[H_A,H_B,a,b]*C[p,q,i,j,a,b]',
        'weinberg_tensor_convention':'(1/2) C5[p,q] (nu_p H0 - e_p H+) (nu_q H0 - e_q H+)',
    }
    if quartic is None:
        output['source_resolved_blocks']=[{
            'matchete_source_index':sid,
            'scalar_pairs':[{
                'heavy_pair_one_based':list(pair),
                'ordered_pair_multiplicity':1 if pair[0]==pair[1] else 2,
                'LLSS_C_pqij_per_NGamma_GeV_inv':_encoded(block),
            } for pair,block in sorted(src.items())]
        } for sid,src in blocks]
        return output
    channels,info=read_diagnostic_quartic_channels(quartic,boundary,source_sha256)
    output['quartic_input']=info
    base=np.zeros((3,3,2,2,4,4),complex)
    source_outputs=[]
    quartic_totals={label:np.zeros_like(base) for label,_ in channels}
    for sid,pairs in blocks:
        by_source=np.zeros_like(base)
        per_quartic=[]
        for label,lam in channels:
            by_quartic=np.zeros_like(base)
            individual=[]
            for (a,b),block in sorted(pairs.items()):
                term=_contract_pair(block,lam,a,b)
                by_quartic+=term
                if include_pair_matrices and np.any(term):
                    individual.append({'heavy_pair_one_based':[a,b],
                                       'multiplicity':1 if a==b else 2,
                                       **project_weinberg(term)})
            by_source+=by_quartic
            quartic_totals[label]+=by_quartic
            per_quartic.append({'quartic_label':label,
                                'conditional_full_SU2_Weinberg':project_weinberg(by_quartic),
                                'pair_contributions':individual})
        base+=by_source
        source_outputs.append({'matchete_source_index':sid,
                               'zero_at_this_benchmark':not bool(pairs),
                               'conditional_full_SU2_Weinberg':project_weinberg(by_source),
                               'quartic_contributions':per_quartic})
    output['per_quartic']=[{'quartic_label':label,
                           'conditional_full_SU2_Weinberg':project_weinberg(quartic_totals[label])}
                          for label,_ in channels]
    grand=project_weinberg(base)
    _response_require(grand['C5_flavour_symmetric'],
             'Projected aggregate is not symmetric in flavour')
    output['per_source']=source_outputs
    output['total']=grand
    output['su2_ward_test_interpretation']=('Tensor algebra for supplied quartic only; '
        'a passing test neither certifies source GammaCC sign nor the completeness '
        'of the quartic input. A failing test forbids interpreting the projected '
        'matrix as the Weinberg coefficient.')
    if mu_s_gev is not None:
        lratio=log(mu_s_gev/mu_f)
        output['log_muS_over_muF']=lratio
        delta = (np.asarray(grand['projected_C5_beta_16pi2_per_NGamma']['real']) +
                 1j*np.asarray(grand['projected_C5_beta_16pi2_per_NGamma']['imag']))*LOOP*lratio
        output['conditional_deltaC5_log_per_NGamma_GeV_inv'] = _encoded(delta)
        output['scale_note']=('Fixed-order log only, does not include one-loop hard '
             'F matching, heavy-scalar finite threshold or downstream SMEFT running.')
    return output


def fullsu2_source_response_load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

# RunFullSU2SourceResponse reference
PROJECT=Path(__file__).resolve().parents[3]


run_fullsu2_source_response_digest = fullsu2_source_response_digest
run_fullsu2_source_response_load_json = fullsu2_source_response_load_json
run_fullsu2_source_response_run_diagnostic = fullsu2_source_response_run_diagnostic


DEFAULT_RELEASE='output/general_observable/lo_fermion_boundary/releases/source_021dcc1e8fe8ba0f'
DEFAULT_OUTPUT='output/general_observable/lo_eft1_mixing/source_su2_response_v1'


def run_fullsu2_source_response_main(argv=None):
    parser=argparse.ArgumentParser(description='CLI for conditional all-16 source-resolved EFT1 SU(2) kernel and Ward audit.')
    parser.add_argument('--release-root',type=Path,default=Path(DEFAULT_RELEASE))
    parser.add_argument('--output-root',type=Path,default=Path(DEFAULT_OUTPUT))
    parser.add_argument('--model',choices=MODELS)
    parser.add_argument('--quartic-root',type=Path,
                        help='OPTIONAL diagnostic quartic inputs, <tag>/quartic.json')
    parser.add_argument('--mu-S-gev',type=float,default=None)
    parser.add_argument('--check-only',action='store_true',help='Validate, print summary, write nothing')
    args=parser.parse_args(argv)
    release=args.release_root.resolve()
    out=args.output_root.resolve()
    allowed=(PROJECT/'output/general_observable/lo_eft1_mixing').resolve()
    if out!=allowed and allowed not in out.parents:
        raise SourceKernelError(f'Output root must be inside {allowed}')
    if not release.is_dir():
        raise FileNotFoundError(f'Fermion source release missing: {release}')
    summary_path=release/'summary.json'
    summary=run_fullsu2_source_response_load_json(summary_path)
    if summary.get('absolute_spinor_normalization_certified') is not False or \
       summary.get('physical_eft1_workers_must_reject_this_as_certified_input') is not True:
        raise SourceKernelError('Unexpected release certificate; inspect before processing')
    rows=summary.get('models')
    if not isinstance(rows,list):
        raise SourceKernelError('Missing release model inventory')
    catalog={r['model']:r for r in rows}
    if args.model is None and set(catalog)!=set(MODELS):
        raise SourceKernelError('Release must contain exactly 16 models')
    selected=(args.model,) if args.model else MODELS
    results=[]
    report_rows=[]
    for model in selected:
        row=catalog.get(model)
        if row is None or row.get('status')!='NumericalLLSSBySourceVerified_SpinorNormalizationOpen':
            raise SourceKernelError(f'{model}: missing/changed release row')
        relative=Path(row['path'])
        if relative.is_absolute() or '..' in relative.parts or relative != Path(tag(model))/'boundary.json':
            raise SourceKernelError(f'{model}: unsafe release path')
        source_path=release/relative
        boundary=run_fullsu2_source_response_load_json(source_path)
        if boundary.get('model')!=model or len(boundary.get('sources',[]))!=row.get('PL_sources'):
            raise SourceKernelError(f'{model}: source count/model mismatch')
        quartic=None
        if args.quartic_root is not None:
            qpath=args.quartic_root/tag(model)/'quartic.json'
            quartic=run_fullsu2_source_response_load_json(qpath)
        value=run_fullsu2_source_response_run_diagnostic(boundary, source_sha256=run_fullsu2_source_response_digest(source_path),
                             quartic=quartic,mu_s_gev=args.mu_S_gev)
        results.append((model,value))
        rec={'model':model, 'source_count':value['source_count'],
             'source_boundary_sha256':value['source_boundary_sha256'],
             'status':value['status']}
        if 'total' in value:
            rec['conditional_SU2_Ward_pass']=value['total']['SU2_Ward_tensor_algebra_pass']
            rec['conditional_SU2_Ward_relative_residual']=value['total']['weinberg_residual_relative']
        report_rows.append(rec)
    batch={'format':'t3-eft1-full-su2-source-response-batch-v1',
           'status':'FullSU2SourceResponsesOnly_NotPhysicalC5',
           'model_count':len(results),
           'fermion_release_summary_sha256':run_fullsu2_source_response_digest(summary_path),
           'quartic_input_kind':'none' if args.quartic_root is None else 'diagnostic_only',
           'physical_C5_computed':False,
           'source_spinor_normalization_certified':False,
           'models':report_rows}
    if args.check_only:
        print(json.dumps(batch,indent=2));return 0
    files=[out/tag(m)/'full_su2_response.json' for m,_ in results]+[out/'summary.json']
    if any(p.exists() for p in files):
        raise FileExistsError('Refusing overwrite of source SU2 response output')
    for model,value in results:
        path=out/tag(model)/'full_su2_response.json'
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    (out/'summary.json').write_text(json.dumps(batch,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(f'Wrote {len(results)} source-resolved full-SU2 responses to {out}')
    print('Physical C5 computed: false; spinor/quartic normalization remains uncertified')
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunFullSU2SourceResponse',)
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.wilson.SourceResponse <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunFullSU2SourceResponse':
        try:
            sys.exit(run_fullsu2_source_response_main())
        except (SourceKernelError, FileExistsError, FileNotFoundError, ValueError) as e:
            print(f'BLOCKED: {e}', file=sys.stderr)
            sys.exit(2)
    return 0




# c5_llss_mixing independent reference
c5llssmixing__doc = 'Independent validation calculations: c5 llss mixing.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from dataclasses import replace
import json
from pathlib import Path
import sympy as sp
from RGE.running.intermediate.tensors.WilsonTensorRGE import calculate_complete_wilson_tensor_rge
from RGE.running.intermediate.tensors.SMTensorBasis import build_weinberg_wilson_tensor
from RGE.running.intermediate.tensors.SMTensorBasis import SparseWilsonLookup
from RGE.running.intermediate.WilsonRGEConstruction import build_scalar_only_rge_context
from RGE.running.intermediate.WilsonRGEConstruction import calculate_component_betas

# CoupledC5C12SymbolicRGE reference
def canon(key):
    i, j, a, b = key
    return (min(i, j), max(i, j), min(a, b), max(a, b))


def simp(value):
    return sp.factor(sp.simplify(value))


def expr(value):
    return sp.sstr(simp(value))


def canonical_entries(tensor):
    output = {}
    for key, value in tensor.items():
        key = canon(key)
        if key in output and simp(output[key] - value) != 0:
            raise ValueError(f"Inconsistent symmetric components for {key}")
        output[key] = simp(value)
    return {k: v for k, v in output.items() if v != 0}


def matched_components(ctx):
    return canonical_entries(ctx.coefficient.entries)


def evaluate_block(ctx, source, components):
    inputs = replace(ctx.inputs)
    # The Wilson coefficient is supplied independently of the renormalisable
    # inputs, so beta is linear in this source (plus its complex conjugate).
    terms = {}
    for key in components:
        res = calculate_complete_wilson_tensor_rge(
            model=ctx.model, inputs=inputs, output_component=key,
            coefficient=source, simplify_each=False,
        )
        terms[key] = {name: simp(val) for name, val in res.items()}
    return terms


def projection(template, beta, components):
    """Exact reference-component projection with an explicit closure residual.

    The result uses the template's original Matchete normalisation.
    Nonzero residuals mean the one-dimensional subspace is not closed.
    """
    support = [k for k in components if template.get(k, 0) != 0]
    if not support:
        raise ValueError("Projection target has no nonzero components")
    ref = support[0]
    ratio = simp(beta.get(ref, sp.S.Zero) / template[ref])
    residuals = {
        ",".join(map(str, k)): expr(
            beta.get(k, sp.S.Zero) - ratio * template.get(k, sp.S.Zero)
        )
        for k in components
        if simp(beta.get(k, sp.S.Zero) -
                ratio * template.get(k, sp.S.Zero)) != 0
    }
    return {
        "reference_component": list(ref),
        "coefficient": expr(ratio),
        "closed": not residuals,
        "residual_component_count": len(residuals),
        "residuals": residuals,
    }


def compute(wilson_seed, quartic_seed, rgbeta, *, only_mixed=False):
    ctx = build_scalar_only_rge_context(wilson_seed, quartic_seed, rgbeta)
    c12 = matched_components(ctx)
    c5 = canonical_entries(build_weinberg_wilson_tensor(
        ctx.model, ctx.fermion_basis, sp.Integer(1)))
    if set(c12) & set(c5):
        raise ValueError("Weinberg and matched LLSS templates overlap")

    if only_mixed:
        outputs = sorted(set(c12) | set(c5))
    else:
        from RGE.running.intermediate.WilsonRGEConstruction import (
            closure_output_components,
        )
        outputs = closure_output_components(ctx)

    result = {
        "status": "Success",
        "kind": "symbolic_operator_mixing_blocks",
        "convention": "16*pi^2 dC/dln(mu) = beta[C]",
        "normalisation": (
            "C5 template kappa=1; C12 template is the Matchete PL seed "
            "including its symbolic Yukawa/MF prefactor"
        ),
        "limitations": (
            "The C12 input is a one-generation matched direction, not "
            "an independently normalised complete LLSS operator basis. "
            "Residuals identify non-closure."
        ),
        "metadata": ctx.metadata,
        "input_templates": {
            "C5": {",".join(map(str,k)): expr(v) for k,v in sorted(c5.items())},
            "C12": {",".join(map(str,k)): expr(v) for k,v in sorted(c12.items())},
        },
        "blocks": {},
    }

    targets = {"C5": c5, "C12": c12}
    for source_name, entries in targets.items():
        expanded = {}
        for (i,j,a,b), value in entries.items():
            for key in ((i,j,a,b),(j,i,a,b),(i,j,b,a),(j,i,b,a)):
                expanded[key] = value
        source = SparseWilsonLookup(expanded)
        betas = evaluate_block(ctx, source, outputs)
        serialized = {
            ",".join(map(str,k)): {
                name: expr(value) for name,value in d.items() if value != 0
            }
            for k,d in betas.items() if d["total"] != 0
        }
        result["blocks"][source_name] = {
            "beta_components": serialized,
            "projections": {}
        }
        for target_name, template in targets.items():
            # Project within the target scalar sector, but retain all canonical
            # L/eC components for the complete closure diagnostic.
            region = set(k for k in outputs if k[2] in
                         ({1,2,3,4} if target_name == "C5" else
                          set(range(5,ctx.model.total_real_scalar_dimension+1)))
                         and k[3] in
                         ({1,2,3,4} if target_name == "C5" else
                          set(range(5,ctx.model.total_real_scalar_dimension+1))))
            region |= set(template)
            region = sorted(region)
            totals = {k: betas.get(k,{}).get("total",sp.S.Zero) for k in region}
            result["blocks"][source_name]["projections"][target_name] = (
                projection(template, totals, region))
    return result


def coupledc5c12_symbolicrge_main():
    ap = argparse.ArgumentParser(description='Exact one-loop EFT1 C5 <-> LLSS symbolic mixing.\n\nThis is an independent symbolic block calculation, not the fixed-order\nproduction threshold flow. It reuses the existing WilsonTensorRGE kernel.\n')
    ap.add_argument("wilson_seed", type=Path)
    ap.add_argument("quartic_seed", type=Path)
    ap.add_argument("eft1_rgbeta", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--only-mixed", action="store_true",
                    help="Fast check of C5 and matched C12 output supports only")
    args = ap.parse_args()
    data = compute(args.wilson_seed, args.quartic_seed, args.eft1_rgbeta,
                   only_mixed=args.only_mixed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, indent=2)+"\\n", encoding="utf-8")
    print("Saved:",args.output)
    for src, block in data["blocks"].items():
        for tgt, proj in block["projections"].items():
            print(f"{src} -> {tgt}: {proj['coefficient']} "
                  f"closed={proj['closed']} residuals={proj['residual_component_count']}")

# AuditC12C5Mixing reference
def canonical(key: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    i, j, a, b = key
    return min(i, j), max(i, j), min(a, b), max(a, b)


def complete_symmetric_entries(mapping):
    """Canonicalise a separately symmetric fermion/scalar tensor, checking clashes."""
    canonical_values = {}
    for key, raw in mapping.items():
        key = canonical(tuple(key))
        value = sp.simplify(raw)
        if key in canonical_values:
            if sp.simplify(canonical_values[key] - value) != 0:
                raise ValueError(f"Tensor symmetry conflict at {key}")
        else:
            canonical_values[key] = value
    full = {}
    for (i, j, a, b), v in canonical_values.items():
        if v == 0:
            continue
        for key in ((i, j, a, b), (j, i, a, b),
                    (i, j, b, a), (j, i, b, a)):
            full[key] = v
    return full


def mixed_yukawa_part(expr):
    """Remove terms surviving when either y1 or y2 is set to zero."""
    y1, y2 = sp.symbols("y1 y2")
    e = sp.expand(expr)
    zero1 = {y1: 0, sp.conjugate(y1): 0}
    zero2 = {y2: 0, sp.conjugate(y2): 0}
    return sp.simplify(
        e - e.subs(zero1) - e.subs(zero2) + e.subs({**zero1, **zero2})
    )


def make_seeds(context):
    raw = getattr(context.coefficient, "entries", None)
    if raw is None:
        raise TypeError("Expected Matchete-derived sparse Wilson entries")
    mixed = {
        k: v
        for k, original in raw.items()
        if (v := mixed_yukawa_part(original)) != 0
    }
    c12 = complete_symmetric_entries(mixed)
    kappa = sp.Symbol("kappa")
    c5 = complete_symmetric_entries(
        build_weinberg_wilson_tensor(
            context.model, context.fermion_basis, kappa
        )
    )
    if not c12:
        raise ValueError("No mixed y1-y2 LLSS tensor components found")
    if not c5:
        raise ValueError("No embedded Weinberg tensor components found")
    return c12, c5


def operator_components(context):
    fb = context.fermion_basis
    l = (fb.global_index("L", 1), fb.global_index("L", 2))
    h = set(context.model.block("H").indices)
    scalars = range(1, context.model.total_real_scalar_dimension + 1)
    c5 = []
    llss = []
    other = []
    for i in l:
        for j in l:
            if j < i:
                continue
            for a in scalars:
                for b in range(a, context.model.total_real_scalar_dimension + 1):
                    key = (i, j, a, b)
                    if a in h and b in h:
                        c5.append(key)
                    elif a not in h and b not in h:
                        llss.append(key)
                    else:
                        other.append(key)
    return {"C5_HH": c5, "LLSS": llss, "mixed_HS": other}


def seed_projection_report(source, target, beta_map, target_keys):
    """Compute component-level projection, plus failures of exact proportionality.

    For the LLSS class, a single C12 basis tensor need not span every allowed
    invariant. We report that distinction rather than discarding residuals.
    """
    generated = {
        ",".join(map(str, k)): sp.sstr(sp.factor(sp.simplify(
            beta_map.get(k, {}).get("total", 0)
        )))
        for k in target_keys
        if sp.simplify(beta_map.get(k, {}).get("total", 0)) != 0
    }
    reference = [k for k in target_keys
                 if sp.simplify(target.get(k, 0)) != 0]
    ratio = None
    residuals = {}
    if reference:
        pivot = reference[0]
        b = sp.simplify(beta_map.get(pivot, {}).get("total", 0))
        ratio = sp.simplify(b / target[pivot])
        for k in target_keys:
            value = sp.simplify(beta_map.get(k, {}).get("total", 0))
            expected = ratio * target.get(k, 0)
            residual = sp.simplify(value - expected)
            if residual != 0:
                residuals[",".join(map(str,k))] = sp.sstr(residual)
    return {
        "source": source,
        "nonzero_target_components": len(generated),
        "generated_components": generated,
        "reference_tensor_component_count": len(reference),
        "proportionality_factor": sp.sstr(ratio) if ratio is not None else None,
        "proportionality_residual_count": len(residuals),
        "proportionality_residuals": residuals,
    }


def audit(context):
    c12, c5 = make_seeds(context)
    groups = operator_components(context)
    results = {}
    for label, seed in (("C12_only", c12), ("C5_only", c5)):
        specialised = replace(context, coefficient=SparseWilsonLookup(seed))
        # Restrict output to external LL channels. No automatic restriction to
        # initially nonzero support: this catches cross-operator generation.
        from RGE.running.intermediate.tensors.WilsonTensorRGE import calculate_complete_wilson_tensor_rge
        betas = {}
        for keys in groups.values():
            for key in keys:
                contributions = calculate_complete_wilson_tensor_rge(
                    model=specialised.model, inputs=specialised.inputs,
                    output_component=key, coefficient=specialised.coefficient,
                    simplify_each=False,
                )
                if sp.simplify(contributions["total"]) != 0:
                    betas[key] = contributions
        results[label] = {}
        for name, keys in groups.items():
            template = c5 if name == "C5_HH" else c12 if name == "LLSS" else {}
            results[label][name] = seed_projection_report(
                label, template, betas, keys
            )
    return {
        "status": "AuditComplete",
        "scope": "one-generation component-level audit, not a full-flavor RGE",
        "c12_seed_components": len(c12),
        "c5_seed_components": len(c5),
        "mixing": results,
        "warning": ("An LLSS component need not lie in the one-dimensional C12 "
                    "subspace. Check proportionality residuals before interpreting "
                    "the entries as a closed 2x2 anomalous-dimension matrix."),
    }


def auditc12c5_mixing_main():
    parser = argparse.ArgumentParser(description='Independent two-seed audit of dimension-five operator mixing in scalar T3 EFT.\n\nDiagnostic only: never changes production matching, RGEs, or numerical results.\n\nUsage:\n python -m validation.rge.wilson.SourceResponse AuditC12C5Mixing --data-dir PATH\n\nThe context is the existing *one-generation* symbolic representation. The C12\nseed is the mixed-y1-y2 part of the Matchete-derived LLSS tensor, while the C5\nseed is an independent Weinberg operator embedded in the same real-scalar basis.\nA nonzero cross block means the corresponding source generates a component of\nthe other operator class; it does NOT establish a complete closed 2x2 EFT basis.\n')
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="Directory containing eft1_after_F_*_seed.json and eft1_rgbeta_rge.json")
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()
    d = args.data_dir
    context = build_scalar_only_rge_context(
        d / "eft1_after_F_wilson_seed.json",
        d / "eft1_after_F_scalar_quartic_seed.json",
        d / "eft1_rgbeta_rge.json",
    )
    result = audit(context)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "c12_seed_components": result["c12_seed_components"],
        "c5_seed_components": result["c5_seed_components"],
        "counts": {s: {t: v["nonzero_target_components"]
                      for t, v in targets.items()}
                   for s, targets in result["mixing"].items()},
        "proportionality_residual_counts": {
            s: {t: v["proportionality_residual_count"]
                for t, v in targets.items()}
            for s, targets in result["mixing"].items()},
        "full_output": str(args.output) if args.output else "not saved",
    }, indent=2))

# ValidateC12C5Mixing reference
KAPPA = sp.Symbol("kappa")
Y1, Y2, MF = sp.symbols("y1 y2 MF")
S = sp.conjugate(Y1) * sp.conjugate(Y2) / MF
LAM_T3 = sp.Symbol("lambdaT3")

def parse(raw):
    return sp.sympify(str(raw), locals={"conjugate": sp.conjugate, "I": sp.I,
                                      "sqrt": sp.sqrt, "kappa": KAPPA})

def equal(a, b):
    return sp.simplify(a - b) == 0

def ratio(audit, source, target):
    return parse(audit["mixing"][source][target]["proportionality_factor"])

def extract_matrix(audit):
    block = audit.get("mixing", {})
    for source in ("C12_only", "C5_only"):
        for target in ("LLSS", "C5_HH", "mixed_HS"):
            item = block[source][target]
            if item["proportionality_residual_count"] != 0:
                raise ValueError(f"Non-closed operator direction {source}->{target}: "
                                 f"{item['proportionality_residual_count']} residuals")
            if target == "mixed_HS" and item["nonzero_target_components"]:
                raise ValueError(f"Additional mixed H/S operators generated by {source}")
    # The ratio for C12_only -> C5_HH is beta_kappa/kappa,
    # and for C5_only -> LLSS is beta_s/s.
    g1212 = ratio(audit, "C12_only", "LLSS")
    g5512 = sp.cancel(ratio(audit, "C12_only", "C5_HH") * KAPPA / S)
    g125 = sp.cancel(ratio(audit, "C5_only", "LLSS") * S / KAPPA)
    g55 = ratio(audit, "C5_only", "C5_HH")
    forbidden = {KAPPA, Y1, Y2, MF}
    for name, value in {"g1212": g1212, "g125": g125,
                        "g5512": g5512, "g55": g55}.items():
        if any(value.has(v, sp.conjugate(v)) for v in forbidden):
            raise ValueError(f"{name} still depends on Wilson seed parameters: {value}")
    return {"gamma_12_12": sp.simplify(g1212),
            "gamma_12_5": sp.simplify(g125),
            "gamma_5_12": sp.simplify(g5512),
            "gamma_5_5": sp.simplify(g55)}

def validate(audit, production=None):
    mat = extract_matrix(audit)
    checks = {}
    checks["forward_lambdaT3"] = equal(
        mat["gamma_5_12"], 4*sp.sqrt(3)*LAM_T3/3)
    checks["reverse_conjugate_lambdaT3"] = equal(
        mat["gamma_12_5"], 8*sp.sqrt(3)*sp.conjugate(LAM_T3)/3)
    checks["offdiagonal_factor_two"] = equal(
        mat["gamma_12_5"], 2*sp.conjugate(mat["gamma_5_12"]))
    checks["both_offdiagonal_nonzero"] = (
        mat["gamma_12_5"] != 0 and mat["gamma_5_12"] != 0
    )
    checks["all_audit_proportionality_residuals_zero"] = all(
        audit["mixing"][src][tgt]["proportionality_residual_count"] == 0
        for src in ("C12_only", "C5_only")
        for tgt in ("C5_HH", "LLSS", "mixed_HS")
    )
    checks["no_mixed_HS_outputs"] = all(
        audit["mixing"][src]["mixed_HS"]["nonzero_target_components"] == 0
        for src in ("C12_only", "C5_only")
    )
    prod_details = {"status": "not_provided"}
    if production is not None:
        diagnostic = production.get("weinberg_subspace_validation") or {}
        if "beta_kappa_16pi2" not in diagnostic:
            raise ValueError("Production JSON lacks Weinberg beta diagnostic")
        production_beta = parse(diagnostic["beta_kappa_16pi2"])
        audit_beta = sp.simplify(mat["gamma_5_12"] * S)
        checks["production_forward_matches_audit"] = equal(
            production_beta, audit_beta
        )
        prod_details = {
            "status": "checked",
            "production_beta_kappa": sp.sstr(production_beta),
            "audit_beta_kappa": sp.sstr(audit_beta),
        }
    # The adapter creates quartic symbols from Matchete's coupling names.
    # No claim about their numerical mapping is made by this tool.
    scalar_symbol_names = sorted({
        symbol.name for name in ("gamma_12_12", "gamma_12_5",
                                "gamma_5_12", "gamma_5_5")
        for symbol in mat[name].free_symbols
    })
    unresolved_higgs_quartic = "λ" in scalar_symbol_names
    return {
        "status": "ChecksPassed" if all(checks.values()) else "ChecksFailed",
        "scope": "one-generation algebraic/source consistency only",
        "anomalous_dimension_matrix": {
            name: sp.sstr(value) for name, value in mat.items()
        },
        "checks": checks,
        "production_comparison": prod_details,
        "scalar_symbols": scalar_symbol_names,
        "higgs_quartic_mapping": {
            "status": "requires_explicit_mapping" if unresolved_higgs_quartic
                      else "no_unicode_lambda_detected",
            "note": ("The quartic tensor adapter uses original Matchete coupling "
                     "names. Do not identify λ with lambdaH without checking "
                     "the model/exported seed and numerical RGBeta dictionary.")
        },
        "independent_physics_normalization_verified": False,
        "full_flavor_closure_verified": False,
    }

def validatec12c5_mixing_main():
    parser = argparse.ArgumentParser(description='Validate the one-generation C12/C5 symbolic mixing audit.\n\nUses the two-seed audit JSON as input. Extracts the four anomalous-dimension\nblocks in canonical coordinates:\n    C12 = (conjugate(y1)*conjugate(y2)/MF) * T12\n    C5 = kappa * T5\nand optionally compares the direct C12->C5 beta with the production\neft1_wilson_rge.json Weinberg diagnostic.\n\nThis tests internal algebra and existing production consistency, NOT an\nindependent field-theoretic derivation of the master anomalous dimension.\n')
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--production-rge", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    audit = json.loads(args.audit.read_text(encoding="utf-8"))
    production = (json.loads(args.production_rge.read_text(encoding="utf-8"))
                  if args.production_rge else None)
    result = validate(audit, production)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["status"] == "ChecksPassed" else 1)


def c5llssmixing__main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CoupledC5C12SymbolicRGE', 'AuditC12C5Mixing', 'ValidateC12C5Mixing')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.wilson.SourceResponse <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CoupledC5C12SymbolicRGE':
        coupledc5c12_symbolicrge_main()
    elif check == 'AuditC12C5Mixing':
        auditc12c5_mixing_main()
    elif check == 'ValidateC12C5Mixing':
        validatec12c5_mixing_main()
    return 0



def _v59_entry_c5_llss_mixing():
    raise SystemExit(c5llssmixing__main())


if __name__ == "__main__":
    raise SystemExit(main())

