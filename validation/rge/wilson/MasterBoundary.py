"""Canonical master-Weyl boundary schema; no inferred spinor/CG factors or implicit certification."""
from __future__ import annotations
import sys as _v59_sys

from hashlib import sha256
import json

from dataclasses import dataclass
from itertools import permutations
from typing import Any, Mapping

import numpy as np

MODELS = tuple(f"{family}_{a:+d}" for family, alphas in {
    "A": (-4, -2, 0), "B": (-3, -1, 1), "C": (-3, -1, 1),
    "D": (-2, 0, 2), "E": (-4, -2, 0, 2),
}.items() for a in alphas)
FORMAT = "t3-eft1-certified-master-weyl-v1"
# Certification requires an external normalization/counterterm derivation, not
# simply a successful numerical Ward check.
CERTIFICATES = (
    "matchete_gamma_cc_to_weyl_factor_and_sign",
    "canonical_C_ijab_operator_normalization",
    "complete_tree_dim5_operator_inventory",
    "other_dim5_sources_audited_at_one_loop",
    "complete_EFT1_yukawa_and_gauge_dictionary",
    "complete_scalar_quartic_counterterms",
    "all_heavy_scalar_components_and_mixed_masses",
    "weinberg_C5_symmetric_convention",
    "MSbar_subtraction_and_matching_log_partition",
)


class BoundaryError(ValueError):
    """Absent/inconsistent physics input: no silent zeros or inferred factors."""


def _finite_float(x: Any, label: str) -> float:
    try:
        result = float(x)
    except (TypeError, ValueError, OverflowError) as exc:
        raise BoundaryError(f"{label}: expected finite float") from exc
    if not np.isfinite(result):
        raise BoundaryError(f"{label}: nonfinite float")
    return result


def _complex_value(value: Any, label: str) -> complex:
    if isinstance(value, Mapping):
        if set(value) != {"real", "imag"}:
            raise BoundaryError(f"{label}: complex object needs real/imag")
        z = complex(_finite_float(value["real"], label),
                    _finite_float(value["imag"], label))
    elif isinstance(value, (int, float)):
        z = complex(_finite_float(value, label))
    else:
        raise BoundaryError(f"{label}: complex entries must be real/imag objects")
    return z


def _complex_array(value: Any, shape: tuple[int, ...], label: str) -> np.ndarray:
    if isinstance(value, Mapping) and set(value) == {"real", "imag"}:
        try:
            arr = np.asarray(value["real"], dtype=float) + 1j * np.asarray(value["imag"], dtype=float)
        except (TypeError, ValueError) as exc:
            raise BoundaryError(f"{label}: invalid complex array") from exc
    else:
        try:
            arr = np.asarray(value, dtype=float).astype(complex)
        except (TypeError, ValueError) as exc:
            raise BoundaryError(f"{label}: invalid real array") from exc
    if arr.shape != shape or not np.isfinite(arr).all():
        raise BoundaryError(f"{label}: expected finite shape {shape}, got {arr.shape}")
    return arr


def encode_matrix(z: np.ndarray) -> dict[str, list]:
    z = np.asarray(z, dtype=complex)
    return {"real": z.real.tolist(), "imag": z.imag.tolist()}


def _index(v: Any, n: int, label: str) -> int:
    if type(v) is not int or not 1 <= v <= n:
        raise BoundaryError(f"{label} must be integer in 1..{n}")
    return v - 1


def _all_perms(key: tuple[int, ...]) -> set[tuple[int, ...]]:
    return set(permutations(key))


def _write_orbit(array: np.ndarray, members: set[tuple[int, ...]], value: complex,
                 occupied: dict[tuple[int, ...], complex], label: str) -> None:
    for key in members:
        if key in occupied and not np.isclose(occupied[key], value, rtol=1e-11, atol=1e-24):
            raise BoundaryError(f"{label}: conflicting symmetry assignments at {key}")
        array[key] = value
        occupied[key] = value


def _read_quartic(components: list, ns: int) -> np.ndarray:
    lam = np.zeros((ns,) * 4, dtype=float)
    used: dict[tuple[int, ...], complex] = {}
    if not isinstance(components, list):
        raise BoundaryError("quartic_components must be a list (possibly empty)")
    for k, row in enumerate(components):
        inds = row.get("indices")
        if not isinstance(inds, list) or len(inds) != 4:
            raise BoundaryError("quartic indices must have length four")
        key = tuple(_index(i, ns, f"quartic[{k}]") for i in inds)
        val = _complex_value(row["value"], f"quartic[{k}]")
        if abs(val.imag) > 1e-14 * max(1, abs(val.real)):
            raise BoundaryError("lambda_abcd is real in the real-scalar basis")
        _write_orbit(lam, _all_perms(key), val.real, used, "quartic")
    return lam


def _read_yukawa(components: list, nf: int, ns: int) -> np.ndarray:
    y = np.zeros((nf, nf, ns), dtype=complex)
    used: dict[tuple[int, ...], complex] = {}
    if not isinstance(components, list):
        raise BoundaryError("yukawa_components must be a list (possibly empty)")
    for k, row in enumerate(components):
        inds = row.get("indices")
        if not isinstance(inds, list) or len(inds) != 3:
            raise BoundaryError("Yukawa indices must have length three")
        i, j, a = (_index(inds[0], nf, "y.i"),
                   _index(inds[1], nf, "y.j"), _index(inds[2], ns, "y.a"))
        z = _complex_value(row["value"], f"yukawa[{k}]")
        _write_orbit(y, {(i, j, a), (j, i, a)}, z, used, "Yukawa")
    return y


def _read_wilson(components: list, nf: int, ns: int, label: str) -> np.ndarray:
    c = np.zeros((nf, nf, ns, ns), dtype=complex)
    used: dict[tuple[int, ...], complex] = {}
    if not isinstance(components, list) or not components:
        raise BoundaryError(f"{label}: nonempty canonical Wilson components required")
    for k, row in enumerate(components):
        inds = row.get("indices")
        if not isinstance(inds, list) or len(inds) != 4:
            raise BoundaryError("Wilson indices must have length four")
        i, j = (_index(inds[0], nf, "C.i"), _index(inds[1], nf, "C.j"))
        a, b = (_index(inds[2], ns, "C.a"), _index(inds[3], ns, "C.b"))
        z = _complex_value(row["value"], f"{label}.components[{k}]")
        orbit = {(fi, fj, sa, sb) for fi, fj in ((i, j), (j, i))
                 for sa, sb in ((a, b), (b, a))}
        _write_orbit(c, orbit, z, used, label)
    return c


@dataclass
class Context:
    model: str
    nf: int
    ns: int
    leptons: tuple[tuple[int, int], ...]
    higgs: tuple[int, int, int, int]
    mu_f: float
    mu_s: float
    yukawa: np.ndarray
    quartic: np.ndarray
    gauge: tuple[tuple[float, tuple[tuple[np.ndarray, np.ndarray], ...]], ...]
    operators: tuple[tuple[str, np.ndarray], ...]
    authority: str
    certificates: dict[str, bool]


def load_boundary(payload: Mapping[str, Any], *, allow_synthetic: bool = False) -> Context:
    if not isinstance(payload, Mapping) or payload.get("format") != FORMAT:
        raise BoundaryError("Expected certified master-Weyl boundary format; legacy ordered tensors forbidden")
    model = payload.get("model")
    if model not in MODELS:
        raise BoundaryError(f"Unknown model: {model}")
    auth = payload.get("authority")
    if auth not in ("certified", "synthetic"):
        raise BoundaryError("authority must be certified or synthetic")
    if auth == "synthetic" and not allow_synthetic:
        raise BoundaryError("Synthetic inputs require explicit allow_synthetic=True")
    certificates = payload.get("certificates")
    if not isinstance(certificates, Mapping):
        raise BoundaryError("Missing explicit certification dictionary")
    certified = {name: certificates.get(name) is True for name in CERTIFICATES}
    if auth == "certified" and not all(certified.values()):
        raise BoundaryError("Physical boundary missing certifications: " +
                            ", ".join(k for k, v in certified.items() if not v))
    if payload.get("scheme") != "MSbar":
        raise BoundaryError("Only explicit MSbar master-RGE convention supported")
    if payload.get("master_lagrangian_convention") != "C_ijab psi_i psi_j phi_a phi_b + hc":
        raise BoundaryError("Unrecognized master Wilson normalization")
    if payload.get("weinberg_lagrangian_convention") != "(1/2) C5_ij (L_i.H)(L_j.H) + hc":
        raise BoundaryError("Unrecognized symmetric C5 normalization")
    nf, ns = payload.get("n_fermions"), payload.get("n_real_scalars")
    if type(nf) is not int or nf < 6 or nf > 100:
        raise BoundaryError("n_fermions must be integer >= 6")
    if type(ns) is not int or ns < 4 or ns > 100:
        raise BoundaryError("n_real_scalars must be integer >= 4")
    raw_leptons = payload.get("lepton_components")
    if not isinstance(raw_leptons, list) or len(raw_leptons) != 3:
        raise BoundaryError("Three [nu,e] lepton flavour pairs required")
    leptons = tuple(tuple(_index(i, nf, "lepton index") for i in pair)
                    for pair in raw_leptons if isinstance(pair, list) and len(pair) == 2)
    if len(leptons) != 3 or len(set(sum((list(x) for x in leptons), []))) != 6:
        raise BoundaryError("Lepton Weyl indices must be six unique components")
    raw_h = payload.get("higgs_real_components")
    if not isinstance(raw_h, list) or len(raw_h) != 4:
        raise BoundaryError("Four [ReH+, ImH+, ReH0, ImH0] indices required")
    higgs = tuple(_index(i, ns, "Higgs index") for i in raw_h)
    if len(set(higgs)) != 4:
        raise BoundaryError("Higgs indices must be unique")
    blocks = payload.get("scalar_field_blocks")
    if not isinstance(blocks, list) or len(blocks) < 3:
        raise BoundaryError("Require explicit Higgs and BOTH heavy scalar field blocks")
    used_scalar_indices: set[int] = set()
    field_names: set[str] = set()
    heavy_count, higgs_count = 0, 0
    for block in blocks:
        if not isinstance(block, Mapping):
            raise BoundaryError("Malformed scalar field block")
        name, role, entries = block.get("name"), block.get("role"), block.get("indices")
        if not isinstance(name, str) or not name or name in field_names:
            raise BoundaryError("Scalar field names must be unique and nonempty")
        if role not in ("Higgs", "heavy"):
            raise BoundaryError("Scalar field role must be Higgs or heavy")
        if not isinstance(entries, list) or not entries:
            raise BoundaryError("Scalar field block needs nonempty component indices")
        inds = [_index(v, ns, name) for v in entries]
        if len(set(inds)) != len(inds) or set(inds) & used_scalar_indices:
            raise BoundaryError("Real scalar component repeated between field blocks")
        if role == "Higgs":
            higgs_count += 1
            if set(inds) != set(higgs):
                raise BoundaryError("Higgs scalar block does not match Higgs projector")
        else:
            heavy_count += 1
        used_scalar_indices.update(inds)
        field_names.add(name)
    if higgs_count != 1 or heavy_count < 2 or used_scalar_indices != set(range(ns)):
        raise BoundaryError("Higgs and BOTH heavy scalar fields must cover the real-scalar basis")
    mu_f = _finite_float(payload.get("mu_F_gev"), "mu_F")
    mu_s = _finite_float(payload.get("mu_S_gev"), "mu_S")
    if not (mu_f > mu_s > 0):
        raise BoundaryError("The fixed ordering requires 0 < mu_S < mu_F")
    y = _read_yukawa(payload.get("yukawa_components"), nf, ns)
    lam = _read_quartic(payload.get("quartic_components"), ns)
    gauge = []
    for k, sector in enumerate(payload.get("gauge_sectors", [])):
        g = _finite_float(sector.get("coupling"), f"gauge[{k}].coupling")
        generators = sector.get("generators")
        if not isinstance(generators, list) or not generators:
            raise BoundaryError("Every declared gauge sector requires complete generator set")
        gens = []
        for n, pair in enumerate(generators):
            f = _complex_array(pair["fermion"], (nf, nf), "fermion generator")
            s = _complex_array(pair["scalar"], (ns, ns), "scalar generator")
            if not np.allclose(f, f.conj().T, atol=1e-10, rtol=1e-10):
                raise BoundaryError(f"Non-Hermitian fermion generator {k}/{n}")
            if not np.allclose(s, s.conj().T, atol=1e-10, rtol=1e-10):
                raise BoundaryError(f"Non-Hermitian scalar generator {k}/{n}")
            gens.append((f, s))
        gauge.append((g, tuple(gens)))
    if not isinstance(payload.get("gauge_sectors"), list):
        raise BoundaryError("gauge_sectors must be explicitly enumerated (empty only if synthetic)")
    if auth == "certified":
        if not gauge:
            raise BoundaryError("Physical SM EFT1 needs explicit SU(2) and U(1) generators")
        raw_sectors = payload["gauge_sectors"]
        named = {row.get("name"): k for k, row in enumerate(raw_sectors)}
        if len(raw_sectors) != 2 or set(named) != {"SU2L", "U1Y"}:
            raise BoundaryError("Certified EFT1 needs exactly named SU2L and U1Y gauge sectors")
        su2 = gauge[named["SU2L"]]
        u1 = gauge[named["U1Y"]]
        if len(su2[1]) != 3 or len(u1[1]) != 1 or su2[0] <= 0 or u1[0] <= 0:
            raise BoundaryError("SU2L needs 3 generators, U1Y needs 1, both with positive g")
        for which in (0, 1):
            T = [x[which] for x in su2[1]]
            U = u1[1][0][which]
            for a, b, z in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                if not np.allclose(T[a]@T[b]-T[b]@T[a], 1j*T[z], rtol=1e-10, atol=1e-10):
                    raise BoundaryError("SU2L generators fail [T1,T2]=iT3 algebra")
            for g in T:
                if not np.allclose(g@U-U@g, 0, rtol=1e-10, atol=1e-10):
                    raise BoundaryError("U1Y must commute with SU2L")
        # Validate the SM Higgs and lepton blocks against the checked repository
        # representation conventions, not just abstract gauge invariance.
        sigma = [np.array([[0, 1], [1, 0]], complex)/2,
                 np.array([[0, -1j], [1j, 0]], complex)/2,
                 np.diag([0.5, -0.5]).astype(complex)]
        for a, f in enumerate(sigma):
            for nu, elec in leptons:
                sub = su2[1][a][0][np.ix_([nu, elec], [nu, elec])]
                if not np.allclose(sub, f, rtol=1e-10, atol=1e-10):
                    raise BoundaryError("Lepton SU2L generators violate source doublet convention")
        uf = u1[1][0][0]
        for nu, elec in leptons:
            if not np.allclose(uf[np.ix_([nu, elec], [nu, elec])],
                               -0.5*np.eye(2), rtol=1e-10, atol=1e-10):
                raise BoundaryError("Lepton U1Y must be -1/2 in the source convention")
        h = list(higgs)
        uh = u1[1][0][1]
        expected = np.zeros((4,4), complex)
        expected[0,1] = expected[2,3] = 0.5j
        expected[1,0] = expected[3,2] = -0.5j
        if not np.allclose(uh[np.ix_(h,h)], expected, rtol=1e-10, atol=1e-10):
            raise BoundaryError("Higgs U1Y=+1/2 real-component convention violated")
        for a,t in enumerate(sigma):
            theta = np.zeros((4,4), complex)
            for p in range(2):
                for q in range(2):
                    x = t[p,q]
                    theta[2*p,2*q] += 1j*x.imag
                    theta[2*p,2*q+1] += 1j*x.real
                    theta[2*p+1,2*q] -= 1j*x.real
                    theta[2*p+1,2*q+1] += 1j*x.imag
            if not np.allclose(su2[1][a][1][np.ix_(h,h)], theta, rtol=1e-10, atol=1e-10):
                raise BoundaryError("Higgs SU2L real-component convention violated")
    raw_ops = payload.get("operators")
    if not isinstance(raw_ops, list) or not raw_ops:
        raise BoundaryError("At least one tree-level operator source required")
    names: set[str] = set()
    ops = []
    for op in raw_ops:
        name = op.get("source_id")
        if not isinstance(name, str) or not name or name in names:
            raise BoundaryError("Unique nonblank operator source_ids required")
        names.add(name)
        ops.append((name, _read_wilson(op.get("components"), nf, ns, name)))
    return Context(str(model), nf, ns, leptons, higgs, mu_f, mu_s,
                   y, lam, tuple(gauge), tuple(ops), str(auth), certified)

# Explicit certified boundary adapter
# Fail-closed adapter for Chat 1's *future* canonical fermion-first handoff.
# 
# The interface is intentionally explicit: original Matchete ordered tensor files
# are never accepted as canonical. No GammaCC/Weyl factors are guessed.

CHAT1_FORMAT = "t3-chat1-canonical-master-weyl-boundary-v1"
CONTEXT_FORMAT = "t3-eft1-renormalizable-couplings-MSbar-v1"


def adapt_chat1_boundary(chat1: Mapping[str, Any],
                         eft1: Mapping[str, Any]) -> dict:
    """Merge certified D5 boundary and scalar/Yukawa/gauge context.

    Chat 1 must provide: {format,model,mu_F_gev,n_fermions,
    n_real_scalars,lepton_components,higgs_real_components,
    canonical_operators:[{source_id,components:[{indices,value}]}],
    certificates:{...}}.

    Other workstream must provide: {format,model,mu_F_gev,mu_S_gev,
    n_fermions,n_real_scalars,lepton_components,higgs_real_components,
    quartic_components,yukawa_components,gauge_sectors,certificates:{...}}
    The certificates are asserted by the responsible workstreams and never
    generated by this adapter.  All nine required certifications must be true.
    """
    if chat1.get("format") != CHAT1_FORMAT:
        raise BoundaryError("Chat 1 must issue its final certified canonical boundary, not ordered data")
    if eft1.get("format") != CONTEXT_FORMAT:
        raise BoundaryError("Missing EFT1 physical quartic/Yukawa/gauge context")
    keys = ("model", "mu_F_gev", "n_fermions", "n_real_scalars",
            "lepton_components", "higgs_real_components", "scalar_field_blocks")
    for key in keys:
        if chat1.get(key) != eft1.get(key):
            raise BoundaryError(f"Chat1/EFT1 contract disagrees on {key}")
    a = chat1.get("certificates", {})
    b = eft1.get("certificates", {})
    if not isinstance(a, dict) or not isinstance(b, dict):
        raise BoundaryError("Each workstream must explicitly supply certifications")
    cert = {name: a.get(name) is True or b.get(name) is True for name in CERTIFICATES}
    # Normalization cannot be vouched for by EFT1 renormalizable-coupling worker.
    for key in ("matchete_gamma_cc_to_weyl_factor_and_sign",
                "canonical_C_ijab_operator_normalization",
                "complete_tree_dim5_operator_inventory",
                "weinberg_C5_symmetric_convention"):
        if a.get(key) is not True:
            raise BoundaryError(f"Only Chat 1 may certify {key}")
    for key in ("complete_EFT1_yukawa_and_gauge_dictionary",
                "complete_scalar_quartic_counterterms",
                "all_heavy_scalar_components_and_mixed_masses",
                "MSbar_subtraction_and_matching_log_partition"):
        if b.get(key) is not True:
            raise BoundaryError(f"Only EFT1 context may certify {key}")
    if not all(cert.values()):
        raise BoundaryError("Some leading-order dim-5 operator classes remain unaudited")
    ops = chat1.get("canonical_operators")
    if not isinstance(ops, list) or not ops:
        raise BoundaryError("Missing Chat1 canonical_operators")
    result = {
        "format": FORMAT, "authority": "certified", "scheme": "MSbar",
        "master_lagrangian_convention": "C_ijab psi_i psi_j phi_a phi_b + hc",
        "weinberg_lagrangian_convention": "(1/2) C5_ij (L_i.H)(L_j.H) + hc",
        **{key: chat1[key] for key in keys},
        "mu_S_gev": eft1.get("mu_S_gev"),
        "operators": ops,
        "quartic_components": eft1.get("quartic_components"),
        "yukawa_components": eft1.get("yukawa_components"),
        "gauge_sectors": eft1.get("gauge_sectors"),
        "certificates": cert,
        "handoff_provenance": {
            "chat1_sha256": sha256(json.dumps(chat1, sort_keys=True).encode()).hexdigest(),
            "eft1_couplings_sha256": sha256(json.dumps(eft1, sort_keys=True).encode()).hexdigest(),
        },
    }
    load_boundary(result)  # Strict structural preflight before writing a file.
    return result

# Canonical master boundary contracts and independently reconstructed Wilson inputs
from Numerical.observables.OscillationLikelihood import resolve_oscillation_target_path

from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from typing import Any, Mapping
import json
import math

import numpy as np
import sympy as sp

STRICT_WILSON_MODELS = ('A_-4', 'D_-2')
STRICT_WILSON_FORMAT = 't3-a4-d2-master-wilson-strict-one-loop-batch13-v1'
B9 = Path('output/parallel_t3/thesis_full_general_joint_scalar_batch9_v1')
B11 = Path('output/parallel_t3/thesis_native_laurent_batch11_v1')
B12 = Path('output/parallel_t3/thesis_conditional_uvfit_batch12_v1')
D_EXTRA = Path('output/general_observable/lo_certification_couplings/ws2_quartic_completion_v1/D_m2/exact_extra_HHSS_reference_tensors.json')
REGISTRY = Path('RGE/running/rgbeta/QuarticRegistry.json')
SM_KEYS = ('gY', 'g2', 'g3', 'lambdaH', 'yu', 'yd', 'ye')
LOOP = 1/(16*math.pi**2)
BASIS_SIZES = {'A_-4': (1,3), 'D_-2': (3,1)}
# Explicit, provisional map. A missing entry is a blocker, not an inferred zero.
CANDIDATE_SOURCE_ALIASES = {
    'λ': 'lambdaH',
    'lambdaT3': 'lambdaT3',
    'lambda12Inv1': 'lambda12',
    'lambda12Inv2': 'lambda12Adj',
    'lambdaH1Inv1': 'lambdaH1',
    'lambdaH1Inv2': 'lambdaH1Adj',
    'lambdaH2Inv1': 'lambdaH2',
    'lambdaH2Inv2': 'lambdaH2Adj',
    'lambdaS1Inv1': 'lambdaS1',
    'lambdaS1Inv2': 'lambdaS1Adj',
    'lambdaS2Inv1': 'lambdaS2',
    'lambdaS2Inv2': 'lambdaS2Adj',
}


def require(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError('Batch13: '+reason)


def digest(path: Path) -> str:
    require(path.is_file(), 'Missing '+str(path))
    return sha256(path.read_bytes()).hexdigest()


def decode_complex(value: Any) -> np.ndarray:
    """Decode Batch1 NPZ trajectory values *or* native serialized JSON values.

    NativeBatch1Trajectory.at_fermion_threshold() returns NumPy arrays,
    including zero-dimensional complex arrays for scalar/gauge couplings.
    general_batch1_api.decode_native() intentionally handles JSON only.
    Retain that strict JSON reader for serialized inputs, and accept the
    already-decoded in-memory numerical state without converting it to JSON.
    """
    if isinstance(value, (np.ndarray, np.generic)):
        arr=np.asarray(value,dtype=np.complex128)
    elif isinstance(value, Mapping) and set(value)=={'real','imag'}:
        re=np.asarray(value['real'],dtype=float)
        im=np.asarray(value['imag'],dtype=float)
        require(re.shape==im.shape,'Mismatched real/imag native coupling shapes')
        arr=re+1j*im
    else:
        from validation.rge.background.contracts import decode_native
        arr=np.asarray(decode_native(value),dtype=np.complex128)
    require(np.isfinite(arr).all(),'Nonfinite native coupling')
    return arr


def encode_complex(arr: Any) -> dict:
    a=np.asarray(arr,complex)
    require(np.isfinite(a).all(), 'Nonfinite complex output')
    return {'real':a.real.tolist(),'imag':a.imag.tolist()}


def symmetric_matrix(a: Any) -> np.ndarray:
    x=np.asarray(a,complex)
    require(x.shape==(3,3) and np.isfinite(x).all(), 'Expected finite 3x3 matrix')
    return (x+x.T)/2


def replace_eft1_log(native_finite: np.ndarray, native_log: np.ndarray,
                     master_log: np.ndarray, master_to_native_factor: float
                     ) -> np.ndarray:
    """Strict O(hbar): original native hard+soft regular PLUS ONE EFT1 log."""
    mats=[symmetric_matrix(z) for z in (native_finite,native_log,master_log)]
    f=float(master_to_native_factor)
    require(np.isfinite(f) and f!=0, 'Explicit nonzero master/native normalization needed')
    return symmetric_matrix(mats[0]-mats[1]+f*mats[2])


def source_to_master(raw: np.ndarray, fermion_labels: tuple[str,...],
                     heavy_rotation: np.ndarray, model: str) -> np.ndarray:
    """Pure formal tensor embedding, NOT a claimed GammaCC/Weyl conversion.

    raw[p,q,i,j,a,b] has two flavour, two SU2 and two heavy-real coordinates.
    source heavy phi_a = U[a,A] * matching heavy phi_A.
    """
    d1,d2=BASIS_SIZES[model]
    n=2*(d1+d2)
    z=np.asarray(raw,complex)
    U=np.asarray(heavy_rotation,float)
    require(z.shape==(3,3,2,2,n,n) and U.shape==(n,n),
            'Wrong source F-tree or scalar rotation dimensions')
    require(np.isfinite(z).all() and np.isfinite(U).all() and
            np.allclose(U.T@U,np.eye(n),rtol=1e-10,atol=1e-10),
            'Source-to-matching scalar rotation must be real orthogonal')
    # The SourceBoundary is separately symmetric under lepton/scalar exchange.
    require(np.allclose(z,z.transpose(1,0,3,2,4,5),rtol=1e-9,atol=1e-25)
            and np.allclose(z,z.swapaxes(4,5),rtol=1e-9,atol=1e-25),
            'Source F-tree is not a symmetric polynomial tensor')
    moved=np.einsum('pqijab,aA,bB->pqijAB',z,U,U,optimize=True)
    fids={v:i for i,v in enumerate(fermion_labels)}
    indices=[fids[f'L[{p},{i}]'] for p in (1,2,3) for i in (1,2)]
    out=np.zeros((len(fermion_labels),len(fermion_labels),4+n,4+n),complex)
    out[np.ix_(indices,indices,range(4,4+n),range(4,4+n))]=(
        moved.transpose(0,2,1,3,4,5).reshape(6,6,n,n))
    require(np.allclose(out,out.swapaxes(0,1),rtol=1e-9,atol=1e-25) and
            np.allclose(out,out.swapaxes(2,3),rtol=1e-9,atol=1e-25),
            'Formal master Wilson tensor lost operator exchange symmetry')
    return out


def sm_yukawa_tensor(couplings: Mapping[str,Any], fermion_labels: tuple[str,...]) -> np.ndarray:
    """Decode native inputs and construct the shared SM Weyl tensor."""
    from validation.rge.wilson.basis import sm_yukawa_tensor as build_sm_yukawa
    values = {name: decode_complex(couplings[name]) for name in ("yu", "yd", "ye")}
    require(all(x.shape == (3, 3) and np.isfinite(x).all() for x in values.values()),
            "SM Yukawas must be finite full 3x3 matrices")
    return build_sm_yukawa(values["yu"], values["yd"], values["ye"],
                           nscalar=12, fermion_labels=fermion_labels)


def gauge_sectors(couplings: Mapping[str,Any], model: str,
                  heavy_rotation: np.ndarray) -> tuple:
    """45-Weyl SM generators and 12-real scalar generators, including SU3c."""
    from validation.rge.wilson.basis import (
        fermion_gauge_generators, real_scalar_generator, spin_generators as su2_generators)
    orig=fermion_gauge_generators()
    d1,d2=BASIS_SIZES[model]
    n=2*(d1+d2)
    rot=np.eye(12)
    rot[4:,4:]=np.asarray(heavy_rotation,float)
    heavy_reps=(('H',2,.5,0),('S1',d1,-2. if model=='A_-4' else -1.,4),
                ('S2',d2,-1. if model=='A_-4' else 0.,4+2*d1))
    scalar={'SU3':np.zeros((8,12,12),complex),
            'SU2':np.zeros((3,12,12),complex),
            'U1':np.zeros((1,12,12),complex)}
    for label,d,y,start in heavy_reps:
        ids=np.arange(start,start+2*d)
        for i,t in enumerate(su2_generators(d)):
            scalar['SU2'][i][np.ix_(ids,ids)]=real_scalar_generator(t)
        scalar['U1'][0][np.ix_(ids,ids)]=real_scalar_generator(y*np.eye(d))
    pairs=[]
    for name,sector in (('g2','SU2'),('gY','U1'),('g3','SU3')):
        g=complex(np.asarray(decode_complex(couplings[name])))
        require(abs(g.imag)<1e-10 and g.real>0, 'Invalid gauge coupling '+name)
        term=tuple((np.asarray(orig[sector][i],complex),
                    rot.T@scalar[sector][i]@rot)
                   for i in range(len(scalar[sector])))
        pairs.append((float(g.real),term))
    return tuple(pairs)


def scalar_quartic_from_matchete(seed: Mapping[str,Any], couplings: Mapping[str,Any],
                                 model: str, heavy_rotation: np.ndarray,
                                 native_source_from_reference: np.ndarray | None = None
                                 ) -> tuple[np.ndarray,dict]:
    """CG-exact native topology quartic, supplemented by all baseline RGBeta columns.

    The *archived* native quartic seed does NOT contain all RG-closed portal/self
    invariants. Reusing it alone would silently discard lambdaH2 in A or
    lambdaH1 in D, for example. Here every allowed baseline RGBeta invariant
    enters explicitly. Only the topology lambdaT3 uses native CGs; its
    RGBeta-normalization still requires independent verification.
    """
    from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
    from validation.rge.wilson.basis import quartic_product as _quartic_product
    from validation.rge.wilson.basis import spin_generators as su2_generators
    d1,d2=BASIS_SIZES[model]
    require(seed.get('ScalarQuarticTermCount')==len(seed.get('ScalarQuarticTerms',[])),
            'Native scalar source inventory malformed')
    names={}
    for term in seed['ScalarQuarticTerms']:
        import re
        a=re.findall(r'Coupling\[([^,\]]+),',term['TermInputForm'])
        require(len(a)==1,'Matchete scalar term has an ambiguous coupling')
        name=a[0]
        target=CANDIDATE_SOURCE_ALIASES.get(name)
        if target is None and name.startswith('lambdaT3ExtraQ'):
            target=name.replace('lambdaT3ExtraQ','lambdaT3GeneralQ',1)
        require(target is not None and target in couplings,
                'Missing scalar native-to-RGBeta map for '+name)
        names[name]=target
    mix=[x for x in seed['ScalarQuarticTerms'] if 'Coupling[lambdaT3,' in x['TermInputForm']]
    require(mix,'No native topology quartic lambdaT3')
    one={'CGRegistry':seed['CGRegistry'],'ScalarQuarticTerms':mix}
    sparse=build_eft1_quartic_tensor(one,d_s1=d1,d_s2=d2,shared_scalar=False)
    lam=complex(np.asarray(decode_complex(couplings['lambdaT3'])))
    source_values={sp.Symbol('lambdaT3'):lam}
    source_mix=np.zeros((12,)*4,float)
    for key,expr in sparse.nonzero_items():
        z=complex(sp.N(expr.subs(source_values),16))
        require(np.isfinite([z.real,z.imag]).all() and
                abs(z.imag)<1e-9*max(1.,abs(z.real)),
                'Topology quartic did not produce a real tensor')
        for orbit in set(permutations(tuple(i-1 for i in key))):
            source_mix[orbit]=z.real
    # Build complete baseline real-scalar V4 fourth-derivative columns.
    # Matches the repository Aminus4EFT1Couplings.quartic_columns definitions.
    def hessian(t,offset):
        t=np.asarray(t,complex)
        d=t.shape[0]
        local=np.zeros((2*d,2*d),float)
        for p in range(d):
            for q in range(d):
                x,y=t[p,q].real,t[p,q].imag
                local[2*p:2*p+2,2*q:2*q+2]=[[x,-y],[y,x]]
        x=np.zeros((12,12),float)
        x[offset:offset+2*d,offset:offset+2*d]=local
        return x
    sh=hessian(np.eye(2),0)
    s1=hessian(np.eye(d1),4)
    s2=hessian(np.eye(d2),4+2*d1)
    sm1=[hessian(t,4) for t in su2_generators(d1)]
    sm2=[hessian(t,4+2*d1) for t in su2_generators(d2)]
    hm=[hessian(t,0) for t in su2_generators(2)]
    columns={
       'lambdaH':.5*_quartic_product(sh,sh),
       'lambdaS1':.5*_quartic_product(s1,s1),
       'lambdaS2':.5*_quartic_product(s2,s2),
       'lambdaH1':_quartic_product(sh,s1),
       'lambdaH2':_quartic_product(sh,s2),
       'lambda12':_quartic_product(s1,s2),
    }
    if d1>1:
        columns['lambdaS1Adj']=sum((.5*_quartic_product(x,x) for x in sm1),
                                    np.zeros((12,)*4))
        columns['lambdaH1Adj']=sum((_quartic_product(h,s) for h,s in zip(hm,sm1)),
                                    np.zeros((12,)*4))
    if d2>1:
        columns['lambdaS2Adj']=sum((.5*_quartic_product(x,x) for x in sm2),
                                    np.zeros((12,)*4))
        columns['lambdaH2Adj']=sum((_quartic_product(h,s) for h,s in zip(hm,sm2)),
                                    np.zeros((12,)*4))
    source_baseline=np.zeros((12,)*4,float)
    for name,base in columns.items():
        require(name in couplings,'Missing independent RG-closed scalar term '+name)
        z=complex(np.asarray(decode_complex(couplings[name])))
        require(abs(z.imag)<1e-10*max(1.,abs(z.real)),
                'Real RG-closed scalar coupling contains imaginary phase: '+name)
        source_baseline+=z.real*base
    # Native Matchete T3MixCG is in a Cartesian-like triplet basis, while
    # baseline RGBeta columns above are ALREADY in spherical spin-1 basis.
    # Transform ONLY the native source terms into that reference basis;
    # applying the triplet rotation to the RGBeta reference terms again would
    # silently mix two incompatible coordinate conventions.
    native_R=(np.eye(8) if native_source_from_reference is None
              else np.asarray(native_source_from_reference,float))
    mass_R=np.asarray(heavy_rotation,float)
    require(native_R.shape==mass_R.shape==(8,8) and
            np.allclose(native_R.T@native_R,np.eye(8),atol=1e-10) and
            np.allclose(mass_R.T@mass_R,np.eye(8),atol=1e-10),
            'Native/reference or D mass-basis rotation not orthogonal')
    nrot=np.eye(12);nrot[4:,4:]=mass_R@native_R
    rrot=np.eye(12);rrot[4:,4:]=mass_R
    native_contribution=np.einsum('abcd,aA,bB,cC,dD->ABCD',
                                source_mix,nrot,nrot,nrot,nrot,optimize=True)
    reference_contribution=np.einsum('abcd,aA,bB,cC,dD->ABCD',
                                   source_baseline,rrot,rrot,rrot,rrot,optimize=True)
    result=native_contribution+reference_contribution
    require(np.isfinite(result).all(),'Nonfinite rotated scalar quartic tensor')
    return result,{
       'source_native_to_RGBeta_candidate_alias_inventory':names,
       'baseline_RG_closed_RGBeta_columns':sorted(columns),
       'missing_archived_portal_and_self_columns_completed_from_RGBeta':True,
       'native_topology_cg_tensor_contribution_included':True,
       'source_Cartesian_to_spherical_rotation_applied_only_to_native_quartics':native_source_from_reference is not None,
       'matchete_RGBeta_native_normalization_certified':False,
       'source_scalar_seed_quartic_count':len(seed['ScalarQuarticTerms'])}


def add_d2_extra_scalar_only(full: np.ndarray, couplings: Mapping[str,Any],
                             heavy_rotation: np.ndarray | None = None) -> dict:
    """Three D(-2) scalar-only RGBeta invariants absent from the archived seed.

    This is a *reference polynomial*, not a certified native/Matchete basis.
    The existence of these three couplings is fixed by the model's RGBeta
    registry. Their phases/orientation require a separate source check.
    """
    names=['lambdaT3GeneralQ000004I1','lambdaT3GeneralQ000013I1',
           'lambdaT3GeneralQ001102I1']
    require(full.shape==(12,)*4,'Full D quartic shape invalid')
    reference=np.zeros((12,)*4,float)
    xyz=sp.symbols('u0:8',real=True)
    z=(xyz[6]+sp.I*xyz[7])/sp.sqrt(2)
    zb=sp.conjugate(z)
    s1sq=sum((xyz[k]**2+xyz[k+1]**2)/2 for k in range(0,6,2))
    polys=(zb**4,z*zb**3,s1sq*zb**2)
    for name,P in zip(names,polys):
        require(name in couplings,'Missing D extra scalar-only quartic '+name)
        c=complex(np.asarray(decode_complex(couplings[name])))
        # Reference invariant V4=-cP-c*P*, matching existing D extra-HHSS
        # geometry convention, not assuming any absolute RGBeta->Matchete map.
        pot=sp.expand(-sp.Float(c.real,17)*(P+sp.conjugate(P))-
                      sp.I*sp.Float(c.imag,17)*(P-sp.conjugate(P)))
        poly=sp.Poly(pot,*xyz)
        for a in range(8):
            for b in range(a,8):
                for cc in range(b,8):
                    for d in range(cc,8):
                        coords=(a,b,cc,d)
                        monomial=sp.prod(xyz[i] for i in coords)
                        val=complex(sp.N(poly.coeff_monomial(monomial),15))
                        val*=math.prod(math.factorial(coords.count(k))
                                       for k in set(coords))
                        require(abs(val.imag)<1e-9,'Nonreal D scalar-only reference quartic')
                        if val.real:
                            for orbit in set(permutations(tuple(4+i for i in coords))):
                                reference[orbit]+=val.real
    R=np.eye(8) if heavy_rotation is None else np.asarray(heavy_rotation,float)
    require(R.shape==(8,8) and np.isfinite(R).all() and
            np.allclose(R.T@R,np.eye(8),atol=1e-10),
            'Invalid D split real scalar transform')
    transform=np.eye(12)
    transform[4:,4:]=R
    full+=np.einsum('abcd,aA,bB,cC,dD->ABCD',reference,
                    transform,transform,transform,transform,optimize=True)
    return {'D2_scalar_only_extra_reference_invariants':names,
            'D2_extra_scalar_only_count':3,
            'D2_scalar_only_extra_RGBeta_to_Matchete_map_certified':False}


def add_d2_extra_hhss(full: np.ndarray, root: Path, couplings: Mapping[str,Any],
                       heavy_rotation: np.ndarray) -> dict:
    """Add the two missing D HHSS reference directions, each once per orbit."""
    from validation.matching.scalar.joint_scalar_source import extra_hhss_from_source
    doc=json.loads((root/D_EXTRA).read_text(encoding='utf-8-sig'))
    reg=json.loads((root/REGISTRY).read_text(encoding='utf-8-sig'))
    values={k:decode_complex(v).item() for k,v in couplings.items()
            if k.startswith('lambdaT3GeneralQ')}
    channels,audit=extra_hhss_from_source(doc,reg,values)
    for q in channels.values():
        qq=np.einsum('ABij,ia,jb->ABab',q,heavy_rotation,heavy_rotation,
                     optimize=True)
        # Independent sorted H,H,S,S combinations prevent over-counting orbit entries.
        for a in range(4):
            for b in range(a,4):
                for c in range(8):
                    for d in range(c,8):
                        v=float(qq[a,b,c,d])
                        if v==0: continue
                        for orbit in set(permutations((a,b,c+4,d+4))):
                            full[orbit]+=v
    return {'extra_hhss_reference_channels':sorted(channels),
            'extra_hhss_basis_mapping_certified':False,
            'remaining_D2_extra_scalar_only_quartic_count':3,
            'source_extra_reference_sha256':digest(root/D_EXTRA)}


def projection(c: np.ndarray, fermion_labels: tuple[str,...]) -> np.ndarray:
    """Project canonical master coefficient: C5 = 4 C[nu_p,nu_q,h0R,h0R]."""
    nu=[fermion_labels.index(f'L[{p},1]') for p in range(1,4)]
    val=4*np.asarray(c[np.ix_(nu,nu,[2],[2])][:,:,0,0],complex)
    return symmetric_matrix(val)


def _relative(a: np.ndarray,b: np.ndarray)->float:
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-100))



# SourceBackedEFT1Batch independent reference
sourcebackedeft1batch__doc = 'Read-only provisional Chat-1 LLSS -> full seven-term EFT1 master diagnostic.\n\nThis module does NOT certify GammaCC, the scalar potential, hard matching,\nadditional dimension-5 operators or physical C5. All computed matrices are\n*per unit unknown source-to-master Weyl factor* N_Gamma.\n\nWritten as a new downstream bridge; no modifications to source modules.\n'

from hashlib import sha256
from math import isfinite, log
from pathlib import Path
from typing import Any, Mapping
import json
import numpy as np

from validation.rge.wilson.SourceResponse import MODELS as sourcebackedeft1batch__MODELS
from validation.rge.wilson.SourceResponse import SOURCE_FORMAT
from validation.rge.wilson.SourceResponse import SourceKernelError
from validation.rge.wilson.SourceResponse import kernel_for_boundary
from validation.rge.wilson.SourceResponse import _parse_coordinates
from validation.rge.wilson.SourceResponse import tag
MASTER_FORMAT = FORMAT
from validation.rge.wilson.SourceResponse import weinberg_template, project_weinberg

sourcebackedeft1batch__FORMAT = 't3-eft1-source-backed-seven-term-diagnostic-v1'
COUPLING_FORMAT = 't3-eft1-explicit-master-couplings-diagnostic-v1'
CONTRACT_FORMAT = 't3-eft1-source-backed-required-couplings-contract-v1'
RESULT_FORMAT = 't3-eft1-source-backed-seven-term-result-v1'
SOURCE_TO_MASTER = 'FORMAL_UNNORMALIZED_N_GAMMA_EXTERNALLY_UNKNOWN'


def _need(condition: bool, reason: str) -> None:
    if not condition:
        raise SourceKernelError(reason)


def sourcebackedeft1batch__digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def read_json(path: Path) -> dict:
    obj = json.loads(Path(path).read_text(encoding='utf-8-sig'))
    _need(isinstance(obj, dict), f'JSON object required: {path}')
    return obj


def _source_layout(boundary: Mapping[str, Any]) -> list[dict]:
    """Use source offsets, NOT representation guesses (D/E have split fields)."""
    ns = boundary['real_scalar_dimension']
    offsets = boundary['scalar_field_offsets_one_based']
    _need(isinstance(offsets, dict) and len(offsets) >= 2,
          'Both scalar species must be present in the source layout')
    ordered = sorted((int(start), name) for name, start in offsets.items())
    _need(len({name for _, name in ordered}) == len(ordered), 'Repeated scalar name')
    _need(ordered[0][0] == 5 and len({p for p, _ in ordered}) == len(ordered),
          'Scalar offsets must begin after the four Higgs real fields')
    blocks = [{'name': 'H', 'role': 'Higgs', 'indices': [1, 2, 3, 4]}]
    for k, (start, name) in enumerate(ordered):
        stop = ordered[k+1][0] if k+1 < len(ordered) else ns+1
        _need(5 <= start < stop <= ns+1, f'Bad real scalar field offsets: {name}')
        blocks.append({'name': name, 'role': 'heavy', 'indices': list(range(start,stop))})
    _need(sum(len(x['indices']) for x in blocks) == ns,
          'Scalar field blocks leave real scalar components unaccounted for')
    return blocks


def _operator_sources(boundary: Mapping[str, Any]) -> list[dict]:
    ns = boundary['real_scalar_dimension']
    outputs = []
    for src in boundary['sources']:
        sid = src['matchete_source_index']
        # _parse_coordinates checks the full distinct exchange orbit, its
        # representative and relative factors before we pass to the master.
        _parse_coordinates(src['independent_symmetric_coordinates'], ns, f'source PL {sid}')
        entries = []
        for row in src['independent_symmetric_coordinates']:
            i,p,j,q,a,b = row['coordinate']
            entries.append({'indices':[2*(p-1)+i,2*(q-1)+j,a,b],
                            'value':{'real':row['coefficient_real'],
                                     'imag':row['coefficient_imag']}})
        if not entries:
            # The master input schema requires one representative per source;
            # represent a *known zero* source by an explicitly zero component.
            entries=[{'indices':[1,1,5,5], 'value': {'real':0.0,'imag':0.0}}]
        outputs.append({'source_id':f'Matchete_PL_{sid}', 'components':entries})
    return outputs


def required_couplings(boundary: Mapping[str, Any], source_sha: str) -> dict:
    """Ready-now 16-model metadata, not invented physical coupling values."""
    checked = kernel_for_boundary(boundary, source_sha256=source_sha)
    blocks = _source_layout(boundary)
    return {
        'format':CONTRACT_FORMAT, 'model':boundary['model'],
        'status':'SourceBoundaryVerified_CouplingsAndSpinorNormalizationMissing',
        'source_boundary_sha256':source_sha,
        'mu_F_gev':float(boundary['mu_F_gev']),
        'n_real_scalars':boundary['real_scalar_dimension'],
        'n_fermions_minimum':6,
        'lepton_components_master_one_based':[[1,2],[3,4],[5,6]],
        'higgs_real_components_one_based':[1,2,3,4],
        'source_scalar_blocks':blocks,
        'PL_matchete_source_indices':[s['matchete_source_index'] for s in boundary['sources']],
        'known_zero_at_benchmark':[s['matchete_source_index'] for s in boundary['sources']
                                   if s['zero_at_this_benchmark']],
        'nonzero_neutral_quartic_pivot_pairs':checked['distinct_nonzero_quartic_pairs'],
        'required_external_input_format':COUPLING_FORMAT,
        'required_external_keys':['format','model','source_boundary_sha256','mu_F_gev',
          'mu_S_gev','n_fermions','n_real_scalars','renormalization_scheme',
          'master_conventions','coverage_assertion','yukawa_components',
          'quartic_channels','gauge_sectors'],
        'full_input_must_contain':['all EFT1 two-Weyl-one-real-scalar Yukawas',
          'all relevant independent real-scalar quartic channels in V4=lambda phi4/4!',
          'gauge couplings and complete SU2L/U1Y generators for every Weyl/scalar component',
          'all other active fermions required for anomalous dimensions',
          'matched mu_F and mu_S in same MSbar scheme'],
        'physical_source_spinor_factor':None,
        'physical_quartic_normalization_verified':False,
        'full_dim5_operator_inventory_verified':False,
        'hard_fermion_one_loop_matching_included':False,
        'joint_scalar_matching_performed':False,
    }


def _merge_quartics(channels: list[dict], ns: int) -> tuple[list[dict], list[dict]]:
    """Add distinct source invariants; never overwrite two channels on one orbit."""
    _need(isinstance(channels, list) and channels, 'Nonempty quartic_channels required')
    total: dict[tuple[int, ...], float] = {}
    source_inventory: list[dict] = []
    labels: set[str] = set()
    for channel in channels:
        _need(isinstance(channel,dict), 'Quartic channels must be objects')
        name=channel.get('label')
        _need(isinstance(name,str) and name and name not in labels,
              'Quartic channel labels must be distinct and nonempty')
        labels.add(name)
        coordinates:dict[tuple[int,...],float]={}
        rows=channel.get('components')
        _need(isinstance(rows,list),f'{name}: components must be a list')
        for row in rows:
            inds=row.get('indices')
            value=row.get('value')
            _need(isinstance(inds,list) and len(inds)==4 and
                  all(type(x) is int and 1<=x<=ns for x in inds),
                  f'{name}: expected 4 one-based scalar indices')
            _need(type(value) in (int,float) and isfinite(float(value)),
                  f'{name}: real finite lambda_abcd required')
            key=tuple(sorted(inds))
            if key in coordinates:
                _need(np.isclose(coordinates[key],value,rtol=0,atol=0),
                      f'{name}: conflicting equivalent quartic permutations {key}')
            coordinates[key]=float(value)
        for key,value in coordinates.items():
            total[key]=total.get(key,0.0)+value
        source_inventory.append({'label':name,'independent_nonzero_components':
                                 sum(bool(v) for v in coordinates.values()),
                                 'entry_count':len(coordinates)})
    merged=[{'indices':list(key),'value':v} for key,v in sorted(total.items()) if v!=0.]
    return merged,source_inventory


def _validate_couplings(couplings: Mapping[str, Any], boundary: Mapping[str,Any],
                        source_sha: str) -> tuple[dict, list[dict]]:
    model=boundary['model']; ns=boundary['real_scalar_dimension']
    _need(isinstance(couplings,Mapping) and couplings.get('format')==COUPLING_FORMAT,
          f'{model}: explicit diagnostic coupling schema required')
    _need(couplings.get('model')==model and
          couplings.get('source_boundary_sha256')==source_sha,
          f'{model}: coupling model/source hash mismatch')
    _need(couplings.get('renormalization_scheme')=='MSbar',
          f'{model}: MSbar scheme required')
    _need(couplings.get('master_conventions') == {
       'master_wilson':'C_ijab psi_i psi_j phi_a phi_b + hc',
       'weinberg':'(1/2) C5_ij (L_i.H)(L_j.H) + hc',
       'quartic':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
    }, f'{model}: master operator definitions missing or changed')
    _need(couplings.get('n_real_scalars')==ns,
          f'{model}: scalar dimension mismatch')
    nf=couplings.get('n_fermions')
    _need(type(nf) is int and 6<=nf<=100, f'{model}: invalid full Weyl basis dimension')
    _need(couplings.get('mu_F_gev')==boundary['mu_F_gev'],
          f'{model}: mu_F disagrees with source')
    mu_s=couplings.get('mu_S_gev')
    _need(type(mu_s) in (int,float) and isfinite(float(mu_s)) and
          0<mu_s<boundary['mu_F_gev'],f'{model}: invalid mu_S')
    coverage=couplings.get('coverage_assertion')
    _need(isinstance(coverage,dict) and coverage.get('authority')=='diagnostic_only',
          f'{model}: mandatory diagnostic-only authority')
    _need(all(coverage.get(k) is True for k in (
        'all_active_weyl_fermion_components_enumerated',
        'all_yukawa_components_enumerated',
        'all_quartic_channels_enumerated',
        'all_gauge_generators_enumerated_or_explicitly_toy_zero',
    )), f'{model}: explicit coupling coverage assertions required (not independently certified)')
    _need(isinstance(couplings.get('yukawa_components'),list),
          f'{model}: Yukawa components must be explicit (empty is a diagnostic zero)')
    gauge=couplings.get('gauge_sectors')
    _need(isinstance(gauge,list),f'{model}: gauge generators must be explicit')
    if not gauge:
        _need(coverage.get('toy_gauge_couplings_set_to_zero') is True,
              f'{model}: omitting gauge generators is only permitted for toy diagnostics')
    else:
        _need(coverage.get('toy_gauge_couplings_set_to_zero') is False,
              f'{model}: gauge status contradictory')
        _need(len(gauge)==2 and {x.get('name') for x in gauge}=={'SU2L','U1Y'},
              f'{model}: need named SU2L and U1Y sectors')
        for sector in gauge:
            _need(len(sector.get('generators',[]))==(3 if sector['name']=='SU2L' else 1),
                  f'{model}: missing gauge generators')
    _need('quartic_components' not in couplings,
          f'{model}: use labelled quartic_channels; do not double count a summed quartic')
    merged,channels=_merge_quartics(couplings.get('quartic_channels'),ns)
    return {
        'format':MASTER_FORMAT,'model':model,'authority':'synthetic',
        'synthetic_notice':'ENGINE-GATE ONLY: real source data, provisional N_Gamma; ' 
          'coupling dictionary supplied diagnostically; do not treat as physical',
        'scheme':'MSbar','mu_F_gev':float(boundary['mu_F_gev']),
        'mu_S_gev':float(mu_s),'n_fermions':nf,'n_real_scalars':ns,
        'lepton_components':[[1,2],[3,4],[5,6]],
        'higgs_real_components':[1,2,3,4],
        'scalar_field_blocks':_source_layout(boundary),
        'master_lagrangian_convention':'C_ijab psi_i psi_j phi_a phi_b + hc',
        'weinberg_lagrangian_convention':'(1/2) C5_ij (L_i.H)(L_j.H) + hc',
        'certificates':{key:False for key in CERTIFICATES},
        'yukawa_components':couplings['yukawa_components'],
        'quartic_components':merged,
        'gauge_sectors':gauge,
        'operators':_operator_sources(boundary),
    },channels


def _operator_fidelity(context, boundary: Mapping[str,Any]) -> dict:
    """Independent actual source tensor -> mapped master tensor check."""
    ns=boundary['real_scalar_dimension']; nf=context.nf
    _need(len(context.operators)==len(boundary['sources']),
          'Master operator count differs from the PL source inventory')
    model=boundary['model']
    max_errors=[]
    for (id_,observed),src in zip(context.operators,boundary['sources']):
        _need(id_==f"Matchete_PL_{src['matchete_source_index']}",
              f'{model}: source ordering or ID changed')
        expected=np.zeros((nf,nf,ns,ns),complex)
        expanded=_parse_coordinates(src['independent_symmetric_coordinates'],ns,id_)
        for (i,p,j,q,a,b),z in expanded.items():
            expected[2*(p-1)+i-1,2*(q-1)+j-1,a-1,b-1]=z
        error=float(np.max(abs(expected-observed)))
        _need(error<=1e-11*max(float(np.max(abs(expected))),1e-300),
              f'{model}/{id_}: master source coordinates not preserved')
        max_errors.append(error)
    return {'PL_sources_preserved':len(context.operators),
            'absolute_max_tensor_conversion_error':max(max_errors,default=0.),
            'fermion_index_map':'source (i,p) 1-based -> master 2*(p-1)+i',
            'scalar_index_map':'source real a -> master same 1-based a',
            'spinor_normalization_factor_applied':None}


def evaluate(boundary: Mapping[str,Any], source_sha: str,
             couplings: Mapping[str,Any], *, trajectory_points: int=21) -> dict:
    """All seven one-loop anomalous-dimension terms: conditional, per N_Gamma."""
    from validation.rge.wilson.FixedOrderWilsonReference import (
        TERMS, calculate_master_beta, solve_boundary, project_c5,
    )
    kernel_for_boundary(boundary,source_sha256=source_sha)
    payload,channels=_validate_couplings(couplings,boundary,source_sha)
    try:
        context=load_boundary(payload,allow_synthetic=True)
        engine=solve_boundary(payload,allow_synthetic=True,
                              trajectory_points=trajectory_points)
    except BoundaryError as exc:
        raise SourceKernelError(f"Master RGE input rejected: {exc}") from exc
    fidelity=_operator_fidelity(context,boundary)
    # Recompute the quartic-only response *independently* from the explicit
    # full master scalar_pair channel (which also contains gauge exchange).
    # Store the full SU2 projection and its independent neutrino pivot.
    qtensor=np.zeros((context.nf,context.nf,context.ns,context.ns),complex)
    term_sums={name:np.zeros((3,3),complex) for name in TERMS}
    for _,op in context.operators:
        qtensor+=np.einsum('abcd,ijcd->ijab',context.quartic,op,optimize=True)
        master=calculate_master_beta(context,op)
        for name in TERMS:
            q,_ward,_sym=project_c5(master[name],context)
            term_sums[name]+=q
    pivot, ward_error, flavour_error=project_c5(qtensor,context)
    leptons=np.array(context.leptons)
    f_indices=leptons.flatten()
    h_indices=np.array(context.higgs)
    sub=qtensor[np.ix_(f_indices,f_indices,h_indices,h_indices)]
    full=np.zeros((3,3,2,2,4,4),complex)
    for p in range(3):
        for q in range(3):
            full[p,q]=sub[2*p:2*p+2,2*q:2*q+2]
    qreport=project_weinberg(full)
    projection=np.asarray(qreport['projected_C5_beta_16pi2_per_NGamma']['real']) +\
               1j*np.asarray(qreport['projected_C5_beta_16pi2_per_NGamma']['imag'])
    _need(np.allclose(pivot,4*full[:,:,0,0,2,2],rtol=1e-12,atol=1e-28),
          'Master-neutral pivot disagrees with source SU2 block')
    scale=float(np.max(abs(pivot)))
    if qreport['SU2_Ward_tensor_algebra_pass']:
        _need(np.linalg.norm(pivot-projection)<=1e-8*max(np.linalg.norm(pivot),1e-300),
              'Passing SU2 Ward test nevertheless disagrees with neutrino pivot')
    for name,mat in term_sums.items():
        got=engine['summed_by_rge_term_beta_C5_16pi2'][name]
        a=np.asarray(got['real'])+1j*np.asarray(got['imag'])
        _need(np.allclose(a,mat,rtol=1e-11,atol=1e-27),
              f'Independent per-operator recomposition failed: {name}')
    return {
        'format':RESULT_FORMAT, 'model':boundary['model'],
        'status':'SourceBackedSevenTermFormalPerNGamma_NotPhysicalC5',
        'source_boundary_sha256':source_sha,
        'source_to_master_fidelity':fidelity,
        'quartic_channel_inventory':channels,
        'mu_F_gev':float(boundary['mu_F_gev']),
        'mu_S_gev':float(context.mu_s),
        'conditional_master_beta_by_rge_term':engine['summed_by_rge_term_beta_C5_16pi2'],
        'conditional_total_beta_C5_16pi2_per_NGamma':engine['total_beta_C5_16pi2'],
        'conditional_total_delta_C5_log_per_NGamma_gev_inv':engine['total_delta_C5_log_gev_inverse'],
        'source_resolved_seven_term_results':engine['operator_results'],
        'trajectory_per_NGamma':engine['trajectory'],
        'quartic_only_SU2_projection':qreport,
        'quartic_only_master_neutrino_pivot_C5_beta':encode_matrix(pivot),
        'quartic_only_master_weinberg_residual_max':ward_error,
        'unphysical_diagnostic_coverage':couplings['coverage_assertion'],
        'physical_C5_computed':False,
        'N_GammaCC_to_master_weyl':None,
        'absolute_spinor_normalization_certified':False,
        'complete_EFT1_coupling_dictionary_independently_certified':False,
        'hard_fermion_one_loop_matching_included':False,
        'other_dim5_operator_classes_audited':False,
        'finite_joint_scalar_matching_included':False,
        'joint_scalar_matching_handoff':{
            'C5_EFT1_log_per_NGamma_gev_inv':engine['total_delta_C5_log_gev_inverse'],
            'full_physical_C5_EFT1_muS':None,
            'ready_for_certified_joint_scalar_matching':False,
            'never_add_this_log_twice':True,
            'note':'Scalar matcher must consume same-muS C5 once, after normalisation.'
        },
    }


def stage22_inventory(stage22: Mapping[str,Any]) -> dict[str,dict]:
    """Read-only geometry inventory. Never interprets symbolic candidates as couplings.

    Stage22 covers extra quartic candidates, not the complete ordinary potential.
    """
    _need(stage22.get('format')=='stage22-aligned-geometry-diagnostics-v1' and
          stage22.get('status')=='ExactConditionalGeometryNotPhysicalCouplingCertification',
          'Unexpected Stage22 diagnostic schema/status')
    for key in ('native_rgbeta_component_basis_verified','physical_prefactors_verified',
                'physical_coupling_map_certified'):
        _need(stage22.get(key) is False,
              'Stage22 is now apparently certified: re-audit the new version, do not assume')
    models=stage22.get('models')
    _need(isinstance(models,dict) and set(models)==set(sourcebackedeft1batch__MODELS),
          'Stage22 diagnostics must describe exactly the sixteen T3 models')
    inventory={}
    for model,blocks in models.items():
        _need(isinstance(blocks,list),'Stage22 model candidate blocks must be a list')
        _need(all(isinstance(b,dict) and b.get('physical_mapping_certified') is False
                  and isinstance(b.get('block'),str) and
                  isinstance(b.get('status'),str) for b in blocks),
              f'{model}: a new or certified quartic geometry record needs inspection')
        inventory[model]={
            'status':'ConditionalGeometryOnly_NotANumericalPotential',
            'extra_quartic_candidate_block_count':len(blocks),
            'candidate_statuses':sorted(set(b['status'] for b in blocks)),
            'physical_prefactors_and_coupling_map_certified':False,
            'ordinary_scalar_quartics_covered_by_this_inventory':False,
            'may_be_used_as_master_quartic_components':False,
        }
    return inventory
