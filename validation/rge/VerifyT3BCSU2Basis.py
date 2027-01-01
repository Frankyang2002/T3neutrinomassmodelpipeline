"""Workstream B: independent SU(2) covariance/generator audit for B(-1)/C(-1).

Consumes the real Matchete generator arrays, v1 native Matchete CG,
RGBeta v5 native mass records, and the v6 conditional bilinear report.
A relative U(1) phase of the two scalar fields CANNOT be inferred from SU(2)
generator data. Hence no physical cross-tool phase certificate is produced.
"""
from __future__ import annotations
import sys as _v59_sys


import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from validation.matching.scalar import bc_mass_checks as previous
ROOT = Path(__file__).resolve().parents[2]
MODELS = ("B_-1", "C_-1")
FORMAT = "t3-bc-live-matchete-su2-generators-v1"
EPS = np.array([[0, 1], [-1, 0]], dtype=complex)
PAULI = np.array([
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=complex) / 2.0
IDENTITY = np.eye(2, dtype=complex)


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError("B/C SU(2) basis audit: " + message)


def load(path: Path) -> dict:
    require(path.is_file(), "Missing input: " + str(path))
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    require(isinstance(data, dict), "Expected JSON object: " + str(path))
    return data


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix_payload(gens_real: object, gens_imag: object) -> np.ndarray:
    try:
        real = np.asarray(gens_real, dtype=float)
        imag = np.asarray(gens_imag, dtype=float)
    except (ValueError, TypeError) as exc:
        raise ValueError("B/C SU(2) basis audit: generator components not numeric") from exc
    require(real.shape == (3, 2, 2) and imag.shape == real.shape,
            "Unexpected generator-array dimensions")
    require(np.all(np.isfinite(real)) and np.all(np.isfinite(imag)),
            "Nonfinite native generator component")
    return real + 1j * imag


def generators_check(gens: np.ndarray, *, tolerance: float = 1e-10) -> dict:
    """Compare actual doublet matrices with a canonical Pauli realisation.

    O changes the ADJOINT generator labels; it is not an inferred scalar
    doublet field rephasing or a unique cross-tool fundamental intertwiner.
    """
    gens = np.asarray(gens, dtype=complex)
    require(gens.shape == (3, 2, 2), "Wrong generator dimensions")
    require(np.all(np.isfinite(gens)), "Nonfinite generator")
    h = max(np.max(abs(g - g.conj().T)) for g in gens)
    traces = max(abs(np.trace(g)) for g in gens)
    trnorm = max(abs(np.trace(gens[a] @ gens[b]) - (0.5 if a == b else 0.0))
                 for a in range(3) for b in range(3))
    require(h < tolerance and traces < tolerance and trnorm < tolerance,
            "Non-Hermitian, non-traceless or incorrectly normalized generators")
    o_complex = np.array([[2 * np.trace(gens[a] @ PAULI[b])
                           for b in range(3)] for a in range(3)])
    o = o_complex.real
    o_imag = float(np.max(abs(o_complex.imag)))
    reconstruction = float(np.max(abs(gens - np.einsum("ab,bij->aij", o, PAULI))))
    orthogonality = float(np.max(abs(o @ o.T - np.eye(3))))
    det = float(np.linalg.det(o))
    require(o_imag < tolerance and reconstruction < tolerance and
            orthogonality < tolerance and abs(abs(det) - 1) < tolerance,
            "Generator basis does not admit an orthogonal adjoint map")
    # The handedness of the ordered native generator basis is measured, not
    # guessed. An orientation-reversed basis has det(O)=-1 and reversed f_abc.
    comm_residual = 0.0
    for a in range(3):
        for b in range(3):
            comm = gens[a] @ gens[b] - gens[b] @ gens[a]
            ref = 1j * np.sign(det) * sum(
                levi(a, b, c) * gens[c] for c in range(3))
            comm_residual = max(comm_residual, float(np.max(abs(comm - ref))))
    require(comm_residual < tolerance,
            "Native SU(2) commutators incompatible with adjoint rotation")
    return {
        "max_hermiticity_residual": float(h),
        "max_traceless_residual": float(traces),
        "max_trace_normalization_residual": float(trnorm),
        "max_adjoint_rotation_imaginary": o_imag,
        "max_generator_reconstruction_residual": reconstruction,
        "max_adjoint_orthogonality_residual": orthogonality,
        "max_su2_commutator_residual": comm_residual,
        "adjoint_rotation_matchete_to_canonical": o.tolist(),
        "adjoint_rotation_determinant": det,
    }


def levi(a: int, b: int, c: int) -> int:
    if len({a, b, c}) != 3:
        return 0
    triples = {(0, 1, 2), (1, 2, 0), (2, 0, 1)}
    return 1 if (a, b, c) in triples else -1


def invariant_check(gens: np.ndarray, cg: np.ndarray, *, trials: int = 32) -> dict:
    """Live native generator/CG compatibility and finite gauge transformations."""
    gens = np.asarray(gens, dtype=complex)
    cg = np.asarray(cg, dtype=complex)
    require(cg.shape == (2, 2), "Native mixed CG is not 2x2")
    k = cg[0, 1]
    require(abs(k) > 1e-12 and np.max(abs(cg - k * EPS)) < 1e-12,
            "Native bilinear CG is not a nonzero epsilon multiple")
    infinitesimal = float(max(np.max(abs(g.T @ cg + cg @ g)) for g in gens))
    require(infinitesimal < 1e-10, "Native CG is not SU(2) invariant")
    rng = np.random.default_rng(20261031)
    finite = 0.0
    action = 0.0
    phase_action = 0.0
    phase_shift_detectable = 0.0
    mu_m = 0.67 - 0.29j
    alpha1, alpha2 = 0.31, -0.47
    for _ in range(trials):
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        angle = float(rng.uniform(-3, 3))
        # exp(2 i angle n_a G_a), since (2n.G)^2=1 for fundamental SU2.
        u = np.cos(angle)*IDENTITY + 2j*np.sin(angle)*np.einsum("a,aij->ij", axis, gens)
        finite = max(finite, float(np.max(abs(u.T @ cg @ u - cg))),
                     float(np.max(abs(u.conj().T @ u - IDENTITY))),
                     float(abs(np.linalg.det(u) - 1)))
        s1 = rng.normal(size=2) + 1j*rng.normal(size=2)
        s2 = rng.normal(size=2) + 1j*rng.normal(size=2)
        m_poly = np.conjugate(s1) @ cg @ np.conjugate(s2)
        m_rot = np.conjugate(u @ s1) @ cg @ np.conjugate(u @ s2)
        action = max(action, abs(m_poly-m_rot))
        # Rephase both Matchete fields relative to fixed RGBeta component labels.
        m_s1 = np.exp(1j*alpha1)*s1
        m_s2 = np.exp(1j*alpha2)*s2
        lm = 2*np.real(mu_m * (np.conjugate(m_s1) @ cg @ np.conjugate(m_s2)))
        mu_r = - k * np.exp(-1j*(alpha1+alpha2)) * mu_m
        vr = 2*np.real(mu_r * (np.conjugate(s1) @ EPS @ np.conjugate(s2)))
        phase_action=max(phase_action,abs(lm+vr))
        wrong_mu_r = -k*mu_m
        wrong_vr = 2*np.real(wrong_mu_r * (np.conjugate(s1) @ EPS @ np.conjugate(s2)))
        phase_shift_detectable=max(phase_shift_detectable,abs(lm+wrong_vr))
    require(finite < 1e-10 and action < 1e-10 and phase_action < 1e-10,
            "Gauge covariance or phase-compensated action equality failed")
    require(phase_shift_detectable > 0.01,
            "Independent field rephasing negative control was insensitive")
    return {
        "matchete_over_canonical_epsilon": [float(k.real),float(k.imag)],
        "infinitesimal_epsilon_covariance_residual": infinitesimal,
        "max_finite_su2_covariance_residual": float(finite),
        "max_gauge_rotated_bilinear_residual": float(action),
        "max_rephased_cross_tool_action_residual": float(phase_action),
        "unrephased_coupling_negative_control": float(phase_shift_detectable),
        "field_phase_example_radians": [alpha1,alpha2],
        "canonical_ratio_if_same_component_phase": [-float(k.real),-float(k.imag)],
        "independent_scalar_u1_phase_fixed_by_generators": False,
    }


def check_generator_document(data: dict) -> dict:
    require(data.get("format") == FORMAT and
            data.get("physical_mapping_certified") is False and
            data.get("relative_field_phase_certified") is False and
            data.get("rgbeta_numeric_generators_extracted") is False,
            "Native generator report format or flags invalid")
    rows = data.get("models")
    require(isinstance(rows,dict) and set(rows) == set(MODELS),
            "Missing native B/C generator results")
    return rows


def audit(generator_report: dict, mat: dict, rgb: dict,
          bilinear_report: dict, *, root: Path = ROOT,
          live_paths: tuple[Path,Path] | None = None) -> dict:
    rows = check_generator_document(generator_report)
    verified = previous.audit_bilinear(mat,rgb,root)
    require(bilinear_report.get("format") == verified["format"] and
            bilinear_report.get("status") == verified["status"] and
            bilinear_report.get("physical_mapping_certified") is False and
            bilinear_report.get("live_matchete_cg_tensor_checked") is True and
            bilinear_report.get("live_rgbeta_massive_lam_symbol_detected") is True,
            "Prior conditional map report is not valid")
    old = bilinear_report.get("models")
    require(isinstance(old,list) and len(old) == 2 and
            [x.get("model") for x in old] == list(MODELS),
            "Wrong prior model ordering")
    for a,b in zip(old,verified["models"]):
        require(a.get("conditional_mu_rgbeta_over_mu_matchete_exact") ==
                b["conditional_mu_rgbeta_over_mu_matchete_exact"] and
                a.get("native_matchete_registered_cg") == b["native_matchete_registered_cg"],
                "Prior conditional model result differs from native source")
    if live_paths is not None:
        saved = bilinear_report.get("live_evidence_sha256")
        require(isinstance(saved,dict) and
                sorted(saved.values()) == sorted(digest(p) for p in live_paths),
                "Native evidence changed after the prior bilinear report")
    result=[]
    for m,old_row in zip(MODELS,old):
        row=rows[m]
        require(isinstance(row,dict) and row.get("model") == m and
                row.get("status") == "LiveMatcheteSU2GeneratorsCaptured" and
                row.get("accessor") == "Matchete`Generators[SU[2], {1}]" and
                row.get("generator_dimensions") == [3,2,2] and
                row.get("relative_field_phase_certified") is False and
                row.get("physical_mapping_certified") is False,
                m + ": native generator probe not successful")
        gens=matrix_payload(row.get("generator_real"),row.get("generator_imag"))
        gencheck=generators_check(gens)
        cg=np.array([[complex(previous.parse_component(v)) for v in line]
                     for line in mat["models"][m]["cg_components_inputform"]],dtype=complex)
        invcheck=invariant_check(gens,cg)
        expected_ratio=-cg[0,1]
        recorded=complex(previous.parse_component(
            old_row["conditional_mu_rgbeta_over_mu_matchete_exact"]))
        require(abs(expected_ratio-recorded) < 1e-12,
                m + ": prior conditional ratio inconsistent with native generators/CG")
        result.append({
            "model":m,
            "native_matchete_su2_generators_checked":True,
            "matchete_generator_and_mixed_cg_covariance_checked":True,
            "rgbeta_canonical_pauli_realization_used":True,
            "rgbeta_native_epsilon_symbol_registered":True,
            "rgbeta_numeric_generator_basis_independently_extracted":False,
            "relative_scalar_field_phase_fixed":False,
            "conditional_mu_rgbeta_over_mu_matchete":old_row[
                "conditional_mu_rgbeta_over_mu_matchete_exact"],
            "generators":gencheck,
            "invariant":invcheck,
            "physical_mapping_certified":False,
        })
    return {
        "format":"t3-bc-independent-su2-native-generator-audit-v1",
        "status":"MatcheteGeneratorsAndCanonicalSU2CovarianceCheckedRelativeFieldPhaseUndetermined",
        "models":result,
        "why_not_physical_certificate":(
            "The RGBeta eps[SU2L@fund,...] is abstract and is realized here "
            "with canonical epsilon/Pauli components. The SU(2) algebra "
            "and invariant tensors do not determine independent U(1) "
            "rephasings of S1 and S2 between the two packages. Under "
            "S1_M=e^(i alpha1) S1_R, S2_M=e^(i alpha2) S2_R, "
            "mu_R=-k exp[-i(alpha1+alpha2)] mu_M."
        ),
        "physical_mapping_certified":False,
        "production_modified":False,
    }


def main(argv: list[str] | None = None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generators",type=Path,required=True)
    p.add_argument("--matchete",type=Path,required=True)
    p.add_argument("--rgbeta",type=Path,required=True)
    p.add_argument("--bilinear",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--root",type=Path,default=ROOT)
    args=p.parse_args(argv)
    require(not args.output.exists(),"Refusing to overwrite previous SU2 output")
    require(args.output not in (args.generators,args.matchete,args.rgbeta,args.bilinear),
            "Output path conflicts with an input")
    paths=(args.generators,args.matchete,args.rgbeta,args.bilinear)
    payload=[load(x) for x in paths]
    result=audit(*payload,root=args.root,live_paths=(args.matchete,args.rgbeta))
    result["input_sha256"]={str(path):digest(path) for path in paths}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for x in result["models"]:
        print(x["model"],"native SU2 covariance = PASS; adjoint determinant =",
              round(x["generators"]["adjoint_rotation_determinant"],6))
    print(result["status"])
    return 0



# AuditT3BCNativeQuarticMassBasis independent reference
auditt3bcnativequarticmassbasis__doc = 'Audit actual Matchete extra-quartic tensors in B/C(-1) scalar mass basis.\n\nRead-only audit of the saved Stage22 *native* Matchete SU(2) tensors and the\nalready verified candidate mixed-doublet mass-basis report. Rotates each\nindependent tensor with the full doublet epsilon map, checks numerical\npolynomials at complex field samples, and retains both independent contractions\nin the 110101 block. No coupling equality with RGBeta, no native Matchete\nfield registry update, no one-loop Match[], and no sequential EFT matching.\n\n    python -u -X utf8 -m validation.rge.VerifyT3BCSU2Basis --all --run-id bc_native_vertices_v1\n'



import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp

from Numerical.matching.mass_basis.ScalarMassBasis import EPS as auditt3bcnativequarticmassbasis__EPS
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
from Numerical.matching.mass_basis.ScalarMassBasis import field_map

ROOT = Path(__file__).resolve().parents[2]
NATIVE = ROOT / 'output/general_t3_stage22/matchete_tensors.json'
MASS_BASIS = ROOT / 'output/general_t3_mass_basis'
OUTPUT = ROOT / 'output/audits/t3_bc_native_quartic_mass_basis'
MODELS = ('B_-1', 'C_-1')
EXPECTED = {
    'lambdaT3ExtraQ110101I1': ('H', 'Hdag', 'S1dag', 'S2dag'),
    'lambdaT3ExtraQ110101I2': ('H', 'Hdag', 'S1dag', 'S2dag'),
    'lambdaT3ExtraQ000112I1': ('S1dag', 'S2', 'S2dag', 'S2dag'),
    'lambdaT3ExtraQ000202I1': ('S1dag', 'S1dag', 'S2dag', 'S2dag'),
    'lambdaT3ExtraQ001201I1': ('S1', 'S1dag', 'S1dag', 'S2dag'),
    'lambdaT3ExtraQ020020I1': ('Hdag', 'Hdag', 'S2', 'S2'),
    'lambdaT3ExtraQ020200I1': ('Hdag', 'Hdag', 'S1dag', 'S1dag'),
}


def auditt3bcnativequarticmassbasis__require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('T3 B/C native quartic mass-basis audit: ' + message)


def read_json(path: Path) -> dict:
    auditt3bcnativequarticmassbasis__require(path.is_file(), 'missing source: ' + str(path))
    value = json.loads(path.read_text(encoding='utf-8-sig'))
    auditt3bcnativequarticmassbasis__require(isinstance(value, dict), 'expected JSON object: ' + str(path))
    return value


def auditt3bcnativequarticmassbasis__digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def complex_matrix(obj: dict, shape: tuple[int, ...]) -> np.ndarray:
    auditt3bcnativequarticmassbasis__require(isinstance(obj, dict) and set(obj) == {'real', 'imag'}, 'complex array schema')
    value = np.asarray(obj['real'], dtype=float) + 1j*np.asarray(obj['imag'], dtype=float)
    auditt3bcnativequarticmassbasis__require(value.shape == shape and np.isfinite(value).all(), 'bad complex matrix')
    return value


def array_payload(a: np.ndarray) -> dict:
    value = np.asarray(a, dtype=complex)
    auditt3bcnativequarticmassbasis__require(np.isfinite(value).all(), 'nonfinite component tensor')
    return {'shape': list(value.shape), 'real': value.real.ravel().tolist(),
            'imag': value.imag.ravel().tolist()}


def native_number(value: str) -> complex:
    """Parse the restricted numeric InputForm emitted by saved native exporter."""
    auditt3bcnativequarticmassbasis__require(isinstance(value, str) and
            re.fullmatch(r'[0-9+\-*/^()\[\]Sqrt\s]+', value) is not None,
            'unexpected native tensor component: ' + repr(value))
    expr = sp.sympify(value.replace('Sqrt[', 'sqrt(').replace(']', ')').replace('^', '**'),
                      locals={'sqrt': sp.sqrt})
    auditt3bcnativequarticmassbasis__require(not expr.free_symbols and expr.is_finite is True,
            'nonnumeric native tensor component')
    z = complex(sp.N(expr, 35))
    auditt3bcnativequarticmassbasis__require(np.isfinite([z.real, z.imag]).all(), 'nonfinite native component')
    return z


def native_tensors(source: dict, model: str) -> dict[str, tuple[tuple[str, ...], np.ndarray]]:
    auditt3bcnativequarticmassbasis__require(source.get('format') == 'stage22-exact-tensors-v1' and
            source.get('source') == 'MatcheteInvariantTensors' and
            source.get('basis') == 'Matchete', 'not an exported Matchete tensor source')
    records = source.get('models', {}).get(model, {}).get('tensors')
    auditt3bcnativequarticmassbasis__require(isinstance(records, list) and len(records) == 7,
            model + ': expected exactly seven independent quartics')
    result = {}
    for record in records:
        name = record.get('symbol')
        auditt3bcnativequarticmassbasis__require(name in EXPECTED and name not in result,
                model + ': missing/duplicate/unknown native invariant ' + str(name))
        species = tuple(record.get('species', ()))
        auditt3bcnativequarticmassbasis__require(species == EXPECTED[name] and record.get('dimensions') == [2]*4 and
                record.get('potential_prefactor') == '1',
                model + '/' + name + ': native invariant contract changed')
        counts = [sum(f == s for f in species)
                  for s in ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')]
        auditt3bcnativequarticmassbasis__require(record.get('counts') == counts, model + '/' + name + ': species mismatch')
        components = record.get('components')
        auditt3bcnativequarticmassbasis__require(isinstance(components, list) and len(components) == 16,
                model + '/' + name + ': missing 2^4 native entries')
        tensor = np.asarray([native_number(z) for z in components], dtype=complex).reshape((2,)*4)
        auditt3bcnativequarticmassbasis__require(np.linalg.norm(tensor) > 0, model + '/' + name + ': zero native tensor')
        result[name] = species, tensor
    auditt3bcnativequarticmassbasis__require(set(result) == set(EXPECTED), model + ': incomplete extra quartic inventory')
    return result


def load_basis(path: Path, model: str) -> MixedDoubletMassBasis:
    report = read_json(path)
    auditt3bcnativequarticmassbasis__require(report.get('format') == 't3-mixed-doublet-mass-basis-transport-v1' and
            report.get('status') == 'ExperimentalMassBasisTensorTransportNoPhysicalMatching' and
            report.get('model') == model and report.get('endpoint') == 'final' and
            report.get('physical_mass_matching_performed') is False and
            report.get('MatcheteRGBetaPhysicalCouplingMapVerified') is False,
            model + ': unexpected source mass-basis certificate')
    data = report.get('basis', {})
    A = complex_matrix(data.get('mass_squared_flavour_matrix_gev2'), (2, 2))
    U = complex_matrix(data.get('unitary_flavour_rotation_U'), (2, 2))
    auditt3bcnativequarticmassbasis__require(np.allclose(A, A.conj().T, atol=1e-8, rtol=1e-12), 'mass matrix not Hermitian')
    basis = MixedDoubletMassBasis.build(model, float(A[0, 0].real),
                                       float(A[1, 1].real), complex(A[0, 1]))
    auditt3bcnativequarticmassbasis__require(not basis.tachyonic and not basis.degenerate and
            np.allclose(basis.A, A, atol=1e-8, rtol=1e-12) and
            np.allclose(U.conj().T @ A @ U, np.diag(basis.eigenvalues_sq),
                        rtol=1e-11, atol=1e-6) and
            np.allclose(U, basis.U, rtol=1e-11, atol=1e-11),
            model + ': saved scalar rotation differs from mass matrix')
    saved = np.asarray(data.get('masses_squared_gev2', []), dtype=float)
    auditt3bcnativequarticmassbasis__require(saved.shape == (2,) and np.allclose(saved, basis.eigenvalues_sq,
                                                rtol=1e-11, atol=1e-6),
            model + ': saved eigenvalues mismatch')
    return basis


def rotate_tensor(tensor: np.ndarray, species: tuple[str, ...], U: np.ndarray
                 ) -> dict[tuple[str, ...], np.ndarray]:
    """Compute T'_{jklm}=T_{abcd} M0_{aj} M1_{bk} M2_{cl} M3_{dm}."""
    auditt3bcnativequarticmassbasis__require(tensor.shape == (2, 2, 2, 2) and len(species) == 4,
            'expected a fourth-order doublet tensor')
    rotated = {}
    for choice in product(*(field_map(field, U) for field in species)):
        labels = tuple(name for name, _ in choice)
        matrices = [matrix for _, matrix in choice]
        term = np.einsum('abcd,ai,bj,ck,dl->ijkl', tensor, *matrices, optimize=True)
        rotated[labels] = rotated.get(labels, np.zeros((2,)*4, dtype=complex)) + term
    return rotated


def verify_polynomial(species: tuple[str, ...], tensor: np.ndarray,
                      rotated: dict[tuple[str, ...], np.ndarray],
                      basis: MixedDoubletMassBasis, *, trials: int = 12,
                      seed: int = 2081) -> float:
    """Compare native old-basis polynomial with explicit rotated components."""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        rand = lambda: rng.normal(size=2) + 1j*rng.normal(size=2)
        h, x, y = rand(), rand(), rand()
        s1, s2 = basis.original_fields(x, y)
        old = {'H':h, 'Hdag':h.conjugate(), 'S1':s1, 'S1dag':s1.conjugate(),
               'S2':s2, 'S2dag':s2.conjugate()}
        new = {'H':h, 'Hdag':h.conjugate(), 'X':x, 'Xdag':x.conjugate(),
               'Y':y, 'Ydag':y.conjugate()}
        before = np.einsum('abcd,a,b,c,d->', tensor, *(old[s] for s in species))
        after = sum(np.einsum('abcd,a,b,c,d->', t, *(new[s] for s in labels))
                    for labels, t in rotated.items())
        residual = abs(before-after)/max(1.0, abs(before), abs(after))
        worst = max(worst, float(residual))
        # The native potential has lambda*T + h.c.; test a genuinely complex coupling.
        lam = 0.23 + 0.37j
        real_residual = (abs(2*np.real(lam*before)-2*np.real(lam*after)) /
                         max(1., abs(2*np.real(lam*before)), abs(2*np.real(lam*after))))
        worst = max(worst, float(real_residual))
    auditt3bcnativequarticmassbasis__require(worst < 3e-12, 'native quartic polynomial transport failed')
    return worst


def shared_independent_block(a: dict, b: dict) -> dict:
    """Verify 110101 I1/I2 remain independent at an identical new field signature."""
    candidates = set(a) & set(b)
    auditt3bcnativequarticmassbasis__require(bool(candidates), 'no shared field labels for independent contractions')
    key = max(sorted(candidates),
              key=lambda k: min(np.linalg.norm(a[k]), np.linalg.norm(b[k])))
    vectors = np.stack([a[key].ravel(), b[key].ravel()])
    singular = np.linalg.svd(vectors, compute_uv=False)
    auditt3bcnativequarticmassbasis__require(singular[0] > 1e-12 and singular[-1] / singular[0] > 1e-9,
            '110101 two independent native SU2 contractions collapsed')
    return {'field_signature':list(key), 'rank':2,
            'small_to_large_singular_value_ratio':float(singular[-1]/singular[0])}


def run_model(model: str, *, native: Path = NATIVE, mass_basis: Path = MASS_BASIS,
              output: Path = OUTPUT, trials: int = 12) -> dict:
    auditt3bcnativequarticmassbasis__require(model in MODELS, 'only B_-1 and C_-1')
    auditt3bcnativequarticmassbasis__require(1 <= trials <= 100, 'invalid trial count')
    mass_path = mass_basis / (model.replace('-', 'm') + '_final_mass_basis.json')
    basis = load_basis(mass_path, model)
    sources = native_tensors(read_json(native), model)
    reports = {}
    transformed = {}
    worst = 0.0
    for i, (name, (species, source)) in enumerate(sources.items()):
        rotated = rotate_tensor(source, species, basis.U)
        residual = verify_polynomial(species, source, rotated, basis, trials=trials,
                                     seed=20900+i)
        worst = max(worst, residual)
        transformed[name] = rotated
        reports[name] = {
            'native_source_species':list(species),
            'native_source_component_norm':float(np.linalg.norm(source)),
            'rotated_terms':[
                {'species':list(labels), 'component_tensor':array_payload(t)}
                for labels, t in sorted(rotated.items())],
            'polynomial_and_hc_max_relative_residual':residual,
            'native_potential_prefactor': '1',
            'rgbeta_coupling_normalization_certified':False,
        }
    independent = shared_independent_block(transformed['lambdaT3ExtraQ110101I1'],
                                            transformed['lambdaT3ExtraQ110101I2'])
    report = {
        'format':'t3-bc-native-matchete-quartic-mass-basis-audit-v1',
        'status':'NativeMatcheteExtraQuarticTensorTransportChecked',
        'model':model, 'source_stage22_matchete_tensors':native.relative_to(ROOT).as_posix()
                 if native.is_relative_to(ROOT) else str(native),
        'source_mass_basis_report':mass_path.relative_to(ROOT).as_posix()
                 if mass_path.is_relative_to(ROOT) else str(mass_path),
        'sha256':{'stage22_matchete_tensors':auditt3bcnativequarticmassbasis__digest(native),
                  'mixed_mass_basis_report':auditt3bcnativequarticmassbasis__digest(mass_path)},
        'native_extra_quartic_count':7,
        'max_native_polynomial_relative_error':worst,
        'two_contraction_110101':independent,
        'quartic_tensors':reports,
        'all_source_vertex_contractions_rotated':False,
        'all_native_extra_quartics_rotated':True,
        'matchete_rgbeta_coupling_map_certified':False,
        'matchete_redefined_mass_basis_lagrangian_validated':False,
        'mass_eigenstate_matchete_match_performed':False,
        'sequential_eft_wilson_matching_performed':False,
        'scope':('Actual saved native Matchete EXTRA quartic tensors only; '
                 'the baseline scalar quartics, Yukawa CGs, and RGBeta-native '
                 'coupling normalization have not been certified by this audit.'),
    }
    output.mkdir(parents=True, exist_ok=True)
    target = output / (model.replace('-', 'm') + '_native_quartic_mass_basis.json')
    auditt3bcnativequarticmassbasis__require(not target.exists(), 'output exists: ' + str(target))
    target.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return report


def auditt3bcnativequarticmassbasis__main() -> int:
    parser = argparse.ArgumentParser(description=auditt3bcnativequarticmassbasis__doc)
    selector = parser.add_mutually_exclusive_group(required=True)
    selector.add_argument('--all', action='store_true')
    selector.add_argument('--model', choices=MODELS)
    parser.add_argument('--run-id', required=True)
    parser.add_argument('--trials', type=int, default=12)
    ns = parser.parse_args()
    auditt3bcnativequarticmassbasis__require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', ns.run_id) is not None,
            'invalid run ID')
    destination = OUTPUT / ns.run_id
    auditt3bcnativequarticmassbasis__require(not destination.exists(), 'run ID already used: ' + str(destination))
    chosen = MODELS if ns.all else (ns.model,)
    failures = []
    rows = []
    for model in chosen:
        try:
            row = run_model(model, output=destination, trials=ns.trials)
            rows.append({'model':model, 'status':row['status'],
                         'max_native_polynomial_relative_error':row['max_native_polynomial_relative_error'],
                         'independent_contraction_rank':row['two_contraction_110101']['rank']})
            print(f'{model}: native tensors 7/7; 110101 rank=2; '
                  f'polynomial residual={row["max_native_polynomial_relative_error"]:.3e}',
                  flush=True)
        except (ValueError, TypeError, OSError, RuntimeError, KeyError,
                np.linalg.LinAlgError) as exc:
            failures.append({'model':model, 'error':str(exc)})
            print(f'{model}: BLOCKED {exc}',flush=True)
    destination.mkdir(parents=True, exist_ok=True)
    summary = {'format':'t3-bc-native-quartic-mass-basis-batch-v1',
               'status':'SourceNativeExtraQuarticTransportChecked' if not failures else 'Incomplete',
               'rows':rows,'errors':failures,
               'physical_matching_certified':False}
    (destination/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',
                                            encoding='utf-8')
    print('Summary:', destination/'summary.json',flush=True)
    return 2 if failures else 0



def _v59_entry_AuditT3BCNativeQuarticMassBasis():
    raise SystemExit(auditt3bcnativequarticmassbasis__main())


if __name__ == "__main__":
    raise SystemExit(main())

