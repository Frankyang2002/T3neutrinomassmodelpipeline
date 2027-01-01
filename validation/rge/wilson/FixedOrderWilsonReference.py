"""Certified-boundary EFT1 -> Weinberg one-loop *source* mixing.

No existing matching/running module is modified.  The master RGE follows
Aebischer--Bresciani--Selimovic, arXiv:2512.16890v1, eq. (4.85), in the
repository's RGE/running/intermediate/tensors/WilsonTensorRGE.py conventions:

 L_5 = C[i,j,a,b] psi_i psi_j phi_a phi_b + h.c.,
 V_4 = lambda[a,b,c,d] phi_a phi_b phi_c phi_d / 4!,
 H^0 = (h_R + i h_I)/sqrt(2),
 L_5^W = (1/2) C5[p,q] (L_p.H)(L_q.H) + h.c.

Consequently C[nu_p,nu_q,h_R,h_R] = C5[p,q]/4.

This is a fixed-overall-one-loop calculation.  The source C^(0) and
renormalizable couplings are frozen at mu_F.  Their one-loop evolution inside
an already-one-loop C5 source starts at two loops.  All seven RGE terms are
kept, including terms that vanish for a particular certified boundary.

The *only* permitted physical input is an explicitly normalized and fully
certified master-tensor boundary.  Legacy Matchete ordered tensors MUST NOT
be passed in directly: their spinor phase/factor is not yet certified.
"""
from __future__ import annotations
import sys as _v59_sys

from math import log, pi
from typing import Any, Mapping
import numpy as np

from validation.rge.wilson.MasterBoundary import (
    Context, BoundaryError, load_boundary, encode_matrix, _complex_array,
)

RESULT_FORMAT = "t3-eft1-one-loop-c5-source-v1"
LOOP = 1.0 / (16.0 * pi**2)
TERMS = (
    "yukawa_wavefunction", "scalar_pair", "mixed_yukawa_gauge",
    "crossed_yukawa", "conjugate_coefficient_yukawa",
    "scalar_anomalous_dimension", "fermion_anomalous_dimension",
)


def _collinear(context: Context) -> tuple[np.ndarray, np.ndarray]:
    """Exact repository gamma_c conventions, with real scalars and Weyl fermions."""
    y = context.yukawa
    gs = np.zeros((context.ns, context.ns), dtype=complex)
    gf = np.zeros((context.nf, context.nf), dtype=complex)
    for coupling, generators in context.gauge:
        for f, s in generators:
            gs -= 4 * coupling**2 * (s @ s)
            gf -= 3 * coupling**2 * (f @ f)
    # gamma_s[a,b] = 1/2 sum_ij (y[j,i,a] y*[j,i,b] + y[j,i,b] y*[j,i,a]).
    gram = np.einsum("ija,ijb->ab", y, y.conj(), optimize=True)
    gs += 0.5 * (gram + gram.T)
    gf += 0.5 * np.einsum("ika,jka->ij", y, y.conj(), optimize=True)
    return gs, gf


def calculate_master_beta(context: Context, c: np.ndarray) -> dict[str, np.ndarray]:
    """All seven terms of the current general WilsonTensorRGE, eq. (4.85).

    Returns 16*pi**2 dC/dln(mu) for *every* tensor component.  This also
    exposes non-Weinberg components for the one-loop closure validation.
    """
    y, lam = context.yukawa, context.quartic
    cc = c.conj()
    dst = {}
    ycontract = np.einsum("kld,klab->dab", y.conj(), c, optimize=True)
    dst["yukawa_wavefunction"] = np.einsum("ijd,dab->ijab", y, ycontract, optimize=True)

    s = np.einsum("abcd,ijcd->ijab", lam, c, optimize=True)
    for coupling, generators in context.gauge:
        for _, theta in generators:
            s -= 2 * coupling**2 * np.einsum("ac,bd,ijcd->ijab", theta, theta, c,
                                             optimize=True)
    dst["scalar_pair"] = 0.5 * (s + s.swapaxes(2, 3))

    base = (2 * np.einsum("jkc,klb,ilac->ijab", y, y.conj(), c, optimize=True)
            + np.einsum("jkb,klc,ilac->ijab", y, y.conj(), c, optimize=True))
    for coupling, generators in context.gauge:
        for tf, ts in generators:
            base += 4 * coupling**2 * np.einsum("lj,bc,ilac->ijab", tf, ts, c,
                                                  optimize=True)
    dst["mixed_yukawa_gauge"] = (base + base.swapaxes(0, 1)
                                  + base.swapaxes(2, 3)
                                  + base.swapaxes(0, 1).swapaxes(2, 3))

    crossed = np.einsum("jla,ikc,lkbc->ijab", y, y, c, optimize=True)
    dst["crossed_yukawa"] = crossed + crossed.transpose(1, 0, 3, 2)

    dst["conjugate_coefficient_yukawa"] = (
        2 * np.einsum("ild,jkd,klab->ijab", y, y, cc, optimize=True)
        + np.einsum("ijd,kld,klab->ijab", y, y, cc, optimize=True))

    gamma_s, gamma_f = _collinear(context)
    gam_s = np.einsum("bd,ijad->ijab", gamma_s, c, optimize=True)
    dst["scalar_anomalous_dimension"] = gam_s + gam_s.swapaxes(2, 3)
    gam_f = np.einsum("jk,ikab->ijab", gamma_f, c, optimize=True)
    dst["fermion_anomalous_dimension"] = gam_f + gam_f.swapaxes(0, 1)
    return dst


def _weinberg_template(c5: np.ndarray, context: Context) -> np.ndarray:
    """Master C_ijab equivalent to (1/2) C5_ij (L.H)(L.H) + h.c."""
    n = context.nf
    ns = context.ns
    t = np.zeros((n, n, ns, ns), dtype=complex)
    hp_r, hp_i, h0_r, h0_i = context.higgs
    mapping = {}
    for p, (nu, elec) in enumerate(context.leptons):
        vnu = np.zeros(ns, dtype=complex)
        ve = np.zeros(ns, dtype=complex)
        vnu[h0_r], vnu[h0_i] = 1 / np.sqrt(2), 1j / np.sqrt(2)
        ve[hp_r], ve[hp_i] = -1 / np.sqrt(2), -1j / np.sqrt(2)
        mapping[nu] = (p, vnu)
        mapping[elec] = (p, ve)
    for i, (p, u) in mapping.items():
        for j, (q, v) in mapping.items():
            t[i, j] = 0.25 * c5[p, q] * (np.outer(u, v) + np.outer(v, u))
    return t


def project_c5(beta: np.ndarray, context: Context) -> tuple[np.ndarray, float, float]:
    """Extract complex symmetric C5, validate its entire LLHH SU(2) orbit.

    The projection is only physical when the total beta is Weinberg-shaped.
    Independent individual diagram terms need *not* pass this test.
    """
    hr = context.higgs[2]
    matrix = 4 * np.array([[beta[p[0], q[0], hr, hr]
                             for q in context.leptons] for p in context.leptons])
    symmetric_residual = float(np.max(np.abs(matrix - matrix.T)))
    matrix = 0.5 * (matrix + matrix.T)
    expected = _weinberg_template(matrix, context)
    ext = [i for pair in context.leptons for i in pair]
    hi = list(context.higgs)
    actual = beta[np.ix_(ext, ext, hi, hi)]
    target = expected[np.ix_(ext, ext, hi, hi)]
    residual = float(np.max(np.abs(actual - target)))
    return matrix, residual, symmetric_residual


def solve_boundary(payload: Mapping[str, Any], *, allow_synthetic: bool = False,
                   ward_rtol: float = 2e-9, ward_atol: float = 1e-26,
                   trajectory_points: int = 21) -> dict:
    """Fixed-order one-loop log, retaining every source and every master term.

    Does not include finite simultaneous-scalar matching or claim a neutrino
    prediction without that matching.  No self-running LLSS iterates are made.
    """
    context = load_boundary(payload, allow_synthetic=allow_synthetic)
    if type(trajectory_points) is not int or not 2 <= trajectory_points <= 1001:
        raise BoundaryError("trajectory_points must be integer in 2..1001")
    log_ratio = log(context.mu_s / context.mu_f)
    factor = LOOP * log_ratio
    operator_results = []
    beta_sum = np.zeros((3, 3), dtype=complex)
    beta_tensor_sum = np.zeros((context.nf, context.nf, context.ns, context.ns), dtype=complex)
    per_term_sum = {name: np.zeros((3, 3), dtype=complex) for name in TERMS}
    for source_id, c in context.operators:
        beta_terms = calculate_master_beta(context, c)
        term_matrices = {}
        total_tensor = np.zeros_like(c)
        for name in TERMS:
            b = beta_terms[name]
            if not np.all(np.isfinite(b)):
                raise BoundaryError(f"{source_id}/{name}: nonfinite beta")
            projected, _, _ = project_c5(b, context)
            per_term_sum[name] += projected
            term_matrices[name] = {
                "beta_C5_16pi2": encode_matrix(projected),
                "delta_C5_log_gev_inverse": encode_matrix(factor * projected),
                "order": "tree_D5_times_one_loop_renormalizable_couplings",
            }
            total_tensor += b
        projected, ward, symmetry = project_c5(total_tensor, context)
        term_error = float(np.max(np.abs(projected - sum((
            _complex_array(term_matrices[name]["beta_C5_16pi2"], (3, 3), name)
            for name in TERMS), np.zeros((3, 3), complex)))))
        if term_error > 1e-9 * max(1e-20, float(np.max(abs(projected)))):
            raise RuntimeError("Internal diagram decomposition fails recomposition")
        beta_sum += projected
        beta_tensor_sum += total_tensor
        operator_results.append({
            "source_id": source_id,
            "beta_C5_16pi2": encode_matrix(projected),
            "delta_C5_log_gev_inverse": encode_matrix(factor * projected),
            "weinberg_subspace_absolute_residual": ward,
            "flavour_symmetric_absolute_residual": symmetry,
            "per_rge_term": term_matrices,
        })
    ward_tolerance = ward_atol + ward_rtol * max(float(np.max(abs(beta_sum))), 1e-30)
    total_matrix_again, total_ward_error, total_symmetry_error = project_c5(beta_tensor_sum, context)
    if not np.allclose(beta_sum, total_matrix_again, rtol=1e-12, atol=1e-28):
        raise RuntimeError("Total tensor and per-source projections disagree")
    physical = (context.authority == "certified" and all(context.certificates.values())
                and total_ward_error <= ward_tolerance)
    if context.authority == "certified" and not physical:
        raise BoundaryError("Certified source does not close into gauge-invariant Weinberg tensor; "
                            f"max Ward residual {total_ward_error:g} > {ward_tolerance:g}")
    expected_sum = sum((per_term_sum[name] for name in TERMS), np.zeros((3, 3), complex))
    if not np.allclose(beta_sum, expected_sum, rtol=1e-11, atol=1e-28):
        raise RuntimeError("Summed source and term channels inconsistent")
    return {
        "format": RESULT_FORMAT, "model": context.model,
        "status": "CertifiedLeadingOneLoopLog_RequiresFiniteJointScalarMatching" if physical
                  else "SyntheticDiagnostic_NotPhysicalC5",
        "authority": context.authority,
        "physics_completeness": {
            "psi2phi2_master_anomalous_dimension_terms_implemented": list(TERMS),
            "external_boundary_certificates": context.certificates,
            "physical_eft1_source_verified": physical,
            "joint_two_scalar_finite_matching_included": False,
            "complete_one_loop_neutrino_mass": False,
            "LLSS_self_running_iterated": False,
        },
        "scheme": "MSbar", "scale_convention": "mu*d/dmu = d/dln(mu)",
        "scales_gev": {"mu_F": context.mu_f, "mu_S": context.mu_s},
        "ln_muS_over_muF": log_ratio,
        "one_over_16pi2": LOOP,
        "operator_results": operator_results,
        "summed_by_rge_term_beta_C5_16pi2": {
            name: encode_matrix(per_term_sum[name]) for name in TERMS},
        "total_beta_C5_16pi2": encode_matrix(beta_sum),
        "total_delta_C5_log_gev_inverse": encode_matrix(factor * beta_sum),
        "trajectory": [{
            "mu_gev": float(context.mu_f * np.exp(log_ratio * k / (trajectory_points - 1))),
            "delta_C5_log_gev_inverse": encode_matrix(
                LOOP * (log_ratio * k / (trajectory_points - 1)) * beta_sum),
        } for k in range(trajectory_points)],
        "matching_interface": {
            "EFT1_C5_muS_equals_C5_muF_plus_log_piece": True,
            "d_delta_C5_log_dln_muS": encode_matrix(LOOP * beta_sum),
            "matching_must_subtract_EFT1_IR_log_once": True,
            "finite_joint_scalar_matching_provided_by_this_module": False,
            "finite_matching_scheme": "must use same MSbar master operator conventions",
            "note": "No finite term is reconstructed from the UV amplitude. "
                    "To avoid double-counting, the finite scalar matching provider "
                    "must specify its EFT1 infrared-log subtraction explicitly.",
        },
        "ward_residual_max": total_ward_error,
        "flavour_symmetry_residual_max": total_symmetry_error,
        "ward_validation_tolerance": ward_tolerance,
        "C5_to_neutrino_mass": "m_nu = -(v^2/2) C5",
    }

# Independent direct hard-Wilson and frozen-log comparison
import argparse
import csv
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
import re
from typing import Any

import numpy as np
import sympy as sp
from scipy.integrate import simpson

from validation.rge.background import ContinuousScalarReference as continuous
from validation.matching import ReferenceContracts as neutrino

ROOT = continuous.ROOT
MODELS = continuous.MODELS
FORMAT = 't3-direct-source-sequential-wilson-candidate-v1'
STATUS = 'CandidateHierarchicalHardPlusTimeResolvedDirectWilsonTransport'
SKIP = 'LegacyOnlyNoSavedHierarchicalHardBoundary'
DEFAULT_OUTPUT_ID = 'direct_wilson_sequential_v1'
HBAR = 1.0 / (16.0 * math.pi**2)


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError('T3 direct sequential Wilson: ' + message)


def sha(path: Path) -> str:
    require(Path(path).is_file(), 'missing input '+str(path))
    return sha256(Path(path).read_bytes()).hexdigest()


def model_sources(model: str) -> tuple[Path, Path]:
    require(model in MODELS, 'unknown T3 model '+model)
    group, alpha = model.split('_')
    token = ('m' if alpha.startswith('-') else 'p') + alpha[1:]
    base = ROOT/f'output/full/hypercharge/T3_{group}_alpha_{token}/data'
    return base/'final_weinberg_coefficient.json', base/'eft1_wilson_rge.json'


def pair_matrix(weights: np.ndarray, y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    """Match project's Majorana orientation: (y1bar y2bar + y2bar y1bar)."""
    w = np.asarray(weights, dtype=complex)
    a, b = np.asarray(y1, dtype=complex), np.asarray(y2, dtype=complex)
    require(a.shape == (3, 3) and b.shape == (3, 3) and w.shape == (3,),
            'invalid heavy-flavour kernel input')
    require(np.isfinite(w).all() and np.isfinite(a).all() and np.isfinite(b).all(),
            'nonfinite heavy flavour input')
    x, z = np.conj(a), np.conj(b)
    return neutrino.validated_c5((x*w)@z.T+(z*w)@x.T)


@dataclass(frozen=True)
class DirectWilsonSource:
    hard: Any
    derivative: Any
    hard_text: str
    beta_text: str
    running_text: str

    def matrix(self, masses: np.ndarray, y1: np.ndarray, y2: np.ndarray,
               lam: complex, *, derivative: bool=False) -> np.ndarray:
        fn = self.derivative if derivative else self.hard
        masses = np.asarray(masses, dtype=float)
        require(masses.shape==(3,) and np.isfinite(masses).all() and np.min(masses)>0,
                'bad fermion threshold masses')
        values=np.asarray([complex(fn(float(m), complex(lam), HBAR)) for m in masses],
                          dtype=complex)
        return pair_matrix(values,y1,y2)


def compile_direct_source(matching: Path, wilson: Path) -> DirectWilsonSource:
    """Source-derived hard term and d/dln(mu) of its direct EFT1 log.

    Different flavour 1/2 conventions are a common source of accidental
    factors of two. We differentiate the authoritative *ordered* running
    kernel and compare its coefficient to the *independent* one-generation
    Wilson RGE, then use the repository's Majorana symmetrisation verbatim.
    """
    from Lagrangian.matching.coefficients.WeinbergCoefficient import load_hierarchical_majorana_c5
    hard_json = neutrino.load(matching)
    wilson_json = neutrino.load(wilson)
    require(hard_json.get('status')=='Success' and
            hard_json.get('scheme')=='fixed_order_one_loop_MSbar_hierarchical' and
            hard_json.get('combined',{}).get('ready_for_physical_majorana_numerics') is True,
            'non-certified saved hierarchical hard coefficient')
    check = wilson_json.get('weinberg_subspace_validation',{})
    require(wilson_json.get('status')=='Success' and wilson_json.get('loop_order')==1
            and wilson_json.get('fixed_order_input')=='tree-level EFT1 Wilson coefficients only'
            and check.get('matches_weinberg_subspace') is True
            and check.get('failure_count')==0,
            'one-generation direct Wilson source not certified')
    symbolic=load_hierarchical_majorana_c5(matching,n_lepton=1,n_heavy=1)
    hard=sp.simplify(symbolic['hard_kernel'])
    running=sp.simplify(symbolic['running_kernel'])
    MF, MS, lam, hbar = sp.symbols('MF MS lambdaT3 hbar')
    derivative=sp.simplify(MS*sp.diff(running,MS))
    free={MF,lam,hbar}
    require(hard.free_symbols <= free and derivative.free_symbols <= free,
            'hard or direct source depends on unhandled scalar masses/couplings')
    require(sp.simplify(running-derivative*sp.log(MS/MF))==0,
            'direct source is not a pure fixed-order log')
    require(sp.simplify(derivative-lam*derivative.subs(lam,1))==0 and
            sp.simplify(hard-lam*hard.subs(lam,1))==0,
            'C5 hard/direct source is not linear in lambdaT3')
    y1,y2=sp.symbols('y1 y2')
    rge_expr=sp.sympify(check['beta_kappa_16pi2'],
                 locals={'sqrt':sp.sqrt,'conjugate':sp.conjugate})
    expected=sp.simplify(rge_expr/(lam*sp.conjugate(y1)*sp.conjugate(y2)/MF))
    actual=sp.simplify(derivative/(hbar*lam/MF))
    require(not expected.free_symbols and sp.simplify(expected-actual)==0,
            'Wilson source beta differs from hierarchical running-log derivative')
    variables=(MF,lam,hbar)
    hfn=sp.lambdify(variables,hard,modules='numpy',cse=True)
    sfn=sp.lambdify(variables,derivative,modules='numpy',cse=True)
    return DirectWilsonSource(hfn,sfn,str(hard),str(expected),str(running))


def heavy_inputs(uv: Any) -> tuple[np.ndarray,np.ndarray,np.ndarray,float]:
    from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
    x=_heavy_mass_basis_data(uv,offdiagonal_atol=1e-7,imaginary_atol=1e-9,
                 takagi_residual_rtol=1e-8,takagi_residual_atol=1e-7)
    require(len(x.masses_gev)==3 and np.min(x.masses_gev)>0,
            'heavy spectrum invalid at fermion threshold')
    return (np.asarray(x.masses_gev,dtype=float),
            np.asarray(x.y1,dtype=complex),np.asarray(x.y2,dtype=complex),
            float(max(x.takagi_residual,x.basis_residual)))


def grouped_hard_boundary(source: DirectWilsonSource, masses: np.ndarray,
                          y1: np.ndarray, y2: np.ndarray, lam: complex,
                          *, mu_f: float) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
    """Relocate per-eigenmass MSbar hard matching to the grouped F scale.

    The saved analytic direct kernel logs ln(MS/MF_r), whereas the numerical
    EFT1 trajectory begins at mu_f. To avoid dropping or double counting
    ln(mu_f/MF_r), put that term in the grouped F boundary before evolving.
    """
    require(np.isfinite(mu_f) and mu_f>0, 'invalid grouped F threshold')
    mf=np.asarray(masses,dtype=float)
    require(mf.shape==(3,) and np.isfinite(mf).all() and np.min(mf)>0,
            'invalid heavy eigenmasses')
    hard=source.matrix(mf,y1,y2,lam)
    weights=np.asarray([complex(source.derivative(float(m),complex(lam),HBAR)) *
                        math.log(mu_f/float(m)) for m in mf],dtype=complex)
    relocation=pair_matrix(weights,y1,y2)
    grouped=neutrino.validated_c5(hard+relocation)
    return hard,relocation,grouped


def historical_frozen_parity(source: DirectWilsonSource, match: Path,
                             uv: Any, eft: Any, masses: np.ndarray,
                             y1: np.ndarray, y2: np.ndarray, lam: complex) -> float:
    """Numerically reproduce original saved frozen-coupling hard+log kernel."""
    from dataclasses import replace
    from validation.matching.fermion.reference_kernels import MatchedKernel
    frozen=replace(eft,lambdaT3=complex(lam)).validated()
    legacy=neutrino.validated_c5(MatchedKernel(match).evaluate(uv,frozen))
    _hard,_relocation,grouped=grouped_hard_boundary(source,masses,y1,y2,lam,
                                                      mu_f=continuous.s34.START)
    predicted=grouped+math.log(continuous.s34.STOP/continuous.s34.START)*source.matrix(masses,y1,y2,lam,derivative=True)
    error=float(np.linalg.norm(predicted-legacy)/max(np.linalg.norm(legacy),1e-300))
    require(np.isfinite(error) and error<3e-8,
            'hierarchical hard+running parity failed: '+str(error))
    return error



# c5_mixing_workflows independent reference
c5mixingworkflows__doc = 'Independent validation calculations: c5 mixing workflows.\n\nOriginal source-specific checks and their acceptance gates remain distinct.\n'

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
from pathlib import Path
import sys
from validation.rge.wilson.MasterBoundary import MODELS as c5mixingworkflows__MODELS
from validation.rge.wilson.MasterBoundary import FORMAT as c5mixingworkflows__FORMAT
from validation.rge.wilson.MasterBoundary import CERTIFICATES
from hashlib import sha256


# BuildSyntheticGeneralEFT1Fixtures reference
build_synthetic_generaleft1_fixtures_ROOT = Path(__file__).resolve().parents[3]



DIMENSIONS = {"A": (1, 3), "B": (2, 2), "C": (2, 2),
              "D": (3, 1), "E": (3, 3)}


def fixture(model: str) -> dict:
    if model not in c5mixingworkflows__MODELS:
        raise ValueError("Unknown model")
    d1, d2 = DIMENSIONS[model[0]]
    ns = 4 + 2*d1 + 2*d2
    s1_r, s1_i = 5, 6
    s2_r, s2_i = 5 + 2*d1, 6 + 2*d1
    # Complex symmetric 3x3 matrix with all three families and CP phases.
    mat = [[complex(2.3e-11/(1+p+q), 2.1e-12*(p+q+1))
            for q in range(3)] for p in range(3)]
    comps_1 = [
        {"indices": [2*p+1, 2*q+1, s1_r, s2_r],
         "value": {"real": mat[p][q].real, "imag": mat[p][q].imag}}
        for p in range(3) for q in range(p, 3)
    ]
    comps_2 = [
        {"indices": [2*p+1, 2*q+1, s1_i, s2_i],
         "value": {"real": -0.31*mat[p][q].real, "imag": 0.2*mat[p][q].imag}}
        for p in range(3) for q in range(p, 3)
    ]
    quartic = [
        {"indices": [3, 3, s1_r, s2_r], "value": 0.09},
        {"indices": [4, 4, s1_r, s2_r], "value": -0.09},
        {"indices": [1, 1, s1_r, s2_r], "value": 0.09},
        {"indices": [2, 2, s1_r, s2_r], "value": -0.09},
        {"indices": [3, 3, s1_i, s2_i], "value": -0.04},
        {"indices": [4, 4, s1_i, s2_i], "value": 0.04},
    ]
    return {
        "format": c5mixingworkflows__FORMAT, "model": model, "authority": "synthetic",
        "synthetic_notice": "NOT PHYSICAL: not gauge invariant or Matchete normalized",
        "scheme": "MSbar", "mu_F_gev": 100000.0, "mu_S_gev": 2000.0,
        "n_fermions": 6, "n_real_scalars": ns,
        "lepton_components": [[1, 2], [3, 4], [5, 6]],
        "higgs_real_components": [1, 2, 3, 4],
        "scalar_field_blocks": [
            {"name": "H", "role": "Higgs", "indices": [1, 2, 3, 4]},
            {"name": "toy_S1", "role": "heavy", "indices": list(range(5, 5+2*d1))},
            {"name": "toy_S2", "role": "heavy", "indices": list(range(5+2*d1, ns+1))},
        ],
        "master_lagrangian_convention": "C_ijab psi_i psi_j phi_a phi_b + hc",
        "weinberg_lagrangian_convention": "(1/2) C5_ij (L_i.H)(L_j.H) + hc",
        "certificates": {name: False for name in CERTIFICATES},
        "yukawa_components": [], "gauge_sectors": [],
        "quartic_components": quartic,
        "operators": [
            {"source_id": "synthetic_LLSS_1", "components": comps_1},
            {"source_id": "synthetic_LLSS_2", "components": comps_2},
        ],
    }


def build_synthetic_generaleft1_fixtures_main(argv=None) -> int:
    p = argparse.ArgumentParser(description='Construct exactly 16 UNPHYSICAL schema/linear-algebra test boundaries.\n\nNo file generated here is a phenomenological T3 prediction.  Only the\nrepresentation *sizes* mimic the five T3 families; holomorphic quartic and\nCG coefficients are synthetic, and full gauge fields are deliberately absent.\n')
    p.add_argument("--output-root", type=Path, required=True)
    args = p.parse_args(argv)
    for model in c5mixingworkflows__MODELS:
        tag = model.replace("+", "p").replace("-", "m")
        dest = args.output_root / tag / "boundary.json"
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("x", encoding="utf-8") as f:
            json.dump(fixture(model), f, indent=2, allow_nan=False)
            f.write("\n")
    print(f"Generated {len(c5mixingworkflows__MODELS)} synthetic-only fixtures in {args.output_root}")
    return 0

# RunGeneralEFT1C5Mixing reference
run_generaleft1c5_mixing_ROOT = Path(__file__).resolve().parents[3]





def _load(path: Path) -> tuple[dict, str]:
    data = path.read_bytes()
    return json.loads(data.decode("utf-8-sig")), sha256(data).hexdigest()


def _write_exclusive(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write("\n")


def run_generaleft1c5_mixing_main(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Run certified/synthetic master-Weyl EFT1 C5 source mixing for 1 or 16 T3 models.\n\nReads inputs without modifying them. All generated output is under an\nexplicit --output-root and uses exclusive file creation (never overwrites).\n')
    parser.add_argument("--boundary-root", type=Path, required=True,
                        help="Directory of <model_tag>/boundary.json files")
    parser.add_argument("--output-root", type=Path,
                        default=Path("output/general_observable/lo_eft1_mixing"))
    parser.add_argument("--model", choices=c5mixingworkflows__MODELS,
                        help="Otherwise process all 16 models")
    parser.add_argument("--allow-synthetic", action="store_true")
    args = parser.parse_args(argv)
    models = (args.model,) if args.model else c5mixingworkflows__MODELS
    results = []
    # Preflight EVERYTHING before writing any file. Existing destinations block.
    for model in models:
        tag = model.replace("+", "p").replace("-", "m")
        boundary = args.boundary_root / tag / "boundary.json"
        dest = args.output_root / tag / "c5_eft1_log.json"
        if dest.exists():
            raise FileExistsError(f"Refusing to overwrite existing output: {dest}")
        raw, fingerprint = _load(boundary)
        if raw.get("model") != model:
            raise ValueError(f"Model tag/boundary mismatch: {model}")
        result = solve_boundary(raw, allow_synthetic=args.allow_synthetic)
        result["source_boundary_sha256"] = fingerprint
        result["source_boundary_path"] = str(boundary)
        results.append((model, dest, result))
    summary_path = args.output_root / "summary.json"
    if summary_path.exists():
        raise FileExistsError(f"Refusing to overwrite existing summary: {summary_path}")
    for _, dest, result in results:
        _write_exclusive(dest, result)
    _write_exclusive(summary_path, {
        "format": "t3-eft1-c5-source-batch-summary-v1",
        "count": len(results), "all16": len(results) == 16,
        "models": [{"model": model, "status": result["status"],
                    "output": str(path), "physical": result["physics_completeness"]["physical_eft1_source_verified"]}
                   for model, path, result in results],
        "finite_joint_scalar_matching_included": False,
        "all16_physical_predictions": all(r["physics_completeness"]["physical_eft1_source_verified"]
                                      for _, _, r in results),
    })
    print(f"Wrote {len(results)} model results: {args.output_root}")
    print("Physical sources:", sum(r["physics_completeness"]["physical_eft1_source_verified"]
                                    for _, _, r in results))
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('BuildSyntheticGeneralEFT1Fixtures', 'RunGeneralEFT1C5Mixing')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.wilson.FixedOrderWilsonReference <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'BuildSyntheticGeneralEFT1Fixtures':
        raise SystemExit(build_synthetic_generaleft1_fixtures_main())
    elif check == 'RunGeneralEFT1C5Mixing':
        raise SystemExit(run_generaleft1c5_mixing_main())
    return 0



def _v59_entry_c5_mixing_workflows():
    raise SystemExit(main())

