"""Stage 18: time-resolved extra-quartic contribution to EFT1 LLHH Wilson tensors.

Experimental *source insertion*, not the full homogeneous/mixing EFT1 Wilson
system. The one-generation Stage17 PL seed is lifted by the same full-flavour
symmetric heavy-index contraction as its tree-level Matchete source. The
matched Wilson seed is held fixed at the F boundary; the TWO complex quartics
run with the already-implemented full renormalisable EFT1 RGBeta equations.

No conversion from the real (i,j,a,b) Wilson tensor to a canonical Weinberg
coefficient is made. No low-energy neutrino mass is predicted here.
"""
from __future__ import annotations

from collections import Counter
from itertools import combinations_with_replacement
import json
import math
from hashlib import sha256

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import sympy as sp
from scipy.integrate import simpson, trapezoid



SOURCE_STATUS = 'ExtraEFT1ScalarPairMixingDerived'
SOURCES = {'y1': sp.Symbol('y1'), 'y2': sp.Symbol('y2')}
MF = sp.Symbol('MF')


def _finite_scalar(value: Any, label: str) -> float:
    try:
        result = float(value)
    except (ValueError, TypeError, OverflowError) as err:
        raise ValueError(f'{label}: finite real scalar required') from err
    if not np.isfinite(result):
        raise ValueError(f'{label}: nonfinite value')
    return result


def _encode(matrix: np.ndarray) -> dict[str, Any]:
    a = np.asarray(matrix, dtype=complex)
    if a.shape != (3, 3) or not np.isfinite(a).all():
        raise ValueError('Wilson tensor flavour component must be a finite complex 3x3 matrix')
    return {'real': a.real.tolist(), 'imag': a.imag.tolist(),
            'frobenius_norm_gev_inverse': float(np.linalg.norm(a, 'fro'))}


@dataclass(frozen=True)
class SourceComponent:
    higgs_pair: tuple[int, int]
    # The coefficient of conjugate(y1)^2/MF and conjugate(y2)^2/MF.
    # Evaluators take the potential-level RGBeta lambdas (not Matchete signs).
    y1_factor: Any
    y2_factor: Any
    analytic: tuple[str, str]

    def evaluate(self, lambda_s2: complex, lambda_s1: complex,
                 flavor_y1: np.ndarray, flavor_y2: np.ndarray) -> np.ndarray:
        params = (complex(lambda_s2), complex(lambda_s1))
        f1 = complex(self.y1_factor(*params))
        f2 = complex(self.y2_factor(*params))
        result = f1 * flavor_y1 + f2 * flavor_y2
        if not np.isfinite(result).all():
            raise ValueError('Extra-EFT1 Wilson source has nonfinite components')
        return result


def compile_stage17_sources(model: str, payload: Mapping[str, Any]) -> tuple[SourceComponent, ...]:
    """Validate and compile the certified Stage17 formal beta expressions.

    Reject any term that does not factor as conj(y_i)^2 / MF times a function
    linear in the two complex quartics, including their conjugates.
    """
    if model not in ('B_m1', 'C_m1'):
        raise ValueError('Only B/C alpha=-1 supported')
    if payload.get('status') != SOURCE_STATUS or payload.get('model') != model:
        raise ValueError('Missing matching successful Stage17 report')
    if payload.get('source_convention') != 'lambda_Matchete=-lambda_RGBeta, same named scalar field basis':
        raise ValueError('Stage17 source-convention certificate mismatch')
    if payload.get('full_eft1_wilson_running_implemented') is not False:
        raise ValueError('Stage17 input has an unexpected completed-Wilson claim')
    if payload.get('extra_low_energy_neutrino_mass') is not None:
        raise ValueError('Stage17 input should not contain a low-energy mass')

    rows = payload.get('components')
    if not isinstance(rows, list) or len(rows) != payload.get('nonzero_weinberg_real_components'):
        raise ValueError('Inconsistent Stage17 Higgs component count')
    if len(rows) != 4:
        raise ValueError('Stage17 expected four independent nonzero Higgs-real components')
    if payload.get('master_rge_term') != 'delta_beta_ijab^(1) = (1/2) sum_swap(a,b),c,d delta_lambda_abcd C_ijcd':
        raise ValueError('Unrecognized Stage17 master RGE convention')

    y1, y2 = SOURCES['y1'], SOURCES['y2']
    b1, b2 = sp.symbols('yb1 yb2')
    l2, l1 = (sp.Symbol(name) for name in ACTIVE_RGBETA)
    lambda_bars = sp.symbols('l2bar l1bar')
    variables = (l2, l1, *lambda_bars)
    quartic_functions: list[SourceComponent] = []
    seen: set[tuple[int,int]] = set()
    for row in rows:
        indices = row.get('higgs_real_indices')
        if (not isinstance(indices, list) or len(indices) != 2 or
            not all(type(i) is int and 1 <= i <= 4 for i in indices) or
            indices[0] > indices[1]):
            raise ValueError('Invalid Stage17 Higgs real indices')
        pair = (indices[0], indices[1])
        if pair in seen:
            raise ValueError('Repeated Higgs real component')
        seen.add(pair)

        expression = row.get('beta_16pi2_expression')
        if not isinstance(expression, str) or not expression.strip():
            raise ValueError('Missing Stage17 beta expression')
        try:
            symbolic = sp.sympify(expression, locals={
                'conjugate': sp.conjugate, 'sqrt': sp.sqrt,
                'lambdaHHdagS2S2': l2, 'lambdaHHdagS1barS1bar': l1,
                'y1': y1, 'y2': y2, 'MF': MF,
            })
        except (TypeError, ValueError, SyntaxError) as err:
            raise ValueError('Stage17 beta expression could not be parsed') from err
        expression_b = sp.expand(symbolic.xreplace({sp.conjugate(y1): b1, sp.conjugate(y2): b2}))
        polynomial = sp.Poly(expression_b, y1, y2, b1, b2)
        parts = {'y1': sp.S.Zero, 'y2': sp.S.Zero}
        for monomial, coeff in polynomial.terms():
            if monomial == (0, 0, 2, 0):
                family = 'y1'
            elif monomial == (0, 0, 0, 2):
                family = 'y2'
            else:
                raise ValueError(f'Unsupported Stage17 Yukawa monomial {monomial}')
            parts[family] += coeff
        if not any(parts.values()):
            raise ValueError('Zero Stage17 beta component is not allowed in the nonzero list')
        factors = []
        analytical = []
        for family in ('y1','y2'):
            # Stage17's seed contains precisely one inverse MF. Divide it out
            # before lifting a one-generation diagonal term to full flavour.
            coefficient = sp.cancel(parts[family] * MF)
            coefficient = coefficient.xreplace({sp.conjugate(l2):lambda_bars[0],
                                                sp.conjugate(l1):lambda_bars[1]})
            if coefficient.free_symbols - set(variables):
                raise ValueError(f'Unsupported symbols in {family} component: {coefficient.free_symbols-set(variables)}')
            p = sp.Poly(sp.expand(coefficient), *variables)
            if p.total_degree() > 1 or p.coeff_monomial(1) != 0:
                raise ValueError('Extra scalar-pair source must be linear and zero at zero extra couplings')
            # Use conjugation as in Stage17, not a phase guessed at the bridge.
            evaluator = sp.lambdify((l2,l1), coefficient.xreplace({
                lambda_bars[0]:sp.conjugate(l2), lambda_bars[1]:sp.conjugate(l1)}), 'numpy')
            factors.append(evaluator)
            analytical.append(sp.sstr(coefficient))
        quartic_functions.append(SourceComponent(pair, factors[0], factors[1], tuple(analytical)))
    return tuple(sorted(quartic_functions, key=lambda x:x.higgs_pair))


def frozen_seed_flavor_contractions(masses: np.ndarray, y1: np.ndarray,
                                    y2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Full flavour lift of the Stage17 one-generation PL tree Wilson seed.

    PL seed has conjugate(y_i)^2/MF. With diagonal positive mass basis, its
    symmetric flavour extension is Sum_r conj(y_i[p,r]) conj(y_i[q,r])/M_r.
    """
    m = np.asarray(masses, dtype=float)
    if m.shape != (3,) or not np.isfinite(m).all() or np.any(m <= 0):
        raise ValueError('Three finite positive heavy masses required')
    result = []
    for label, yy in (('y1', y1), ('y2', y2)):
        yy = np.asarray(yy, dtype=complex)
        if yy.shape != (3,3) or not np.isfinite(yy).all():
            raise ValueError(f'{label} must be a finite 3x3 matrix')
        c = np.conjugate(yy)
        form = (c / m[None,:]) @ c.T
        if not np.allclose(form,form.T,rtol=1e-12,atol=1e-28):
            raise ValueError('Wilson PL flavour contraction is not symmetric')
        result.append(form)
    return tuple(result)


def integrate_source_over_eft1(components: tuple[SourceComponent, ...],
                                trajectory, masses: np.ndarray,
                                y1: np.ndarray, y2: np.ndarray) -> dict[str, Any]:
    """Integrate *only* the extra-quartic source from F down to scalar threshold.

    The EFT1 state and its quartics run at one loop, while the Stage17 PL
    tree Wilson coefficients are fixed at the F matching boundary. This is
    not the complete Wilson-system evolution or a final C5 matching.
    """
    if len(components) != 4:
        raise ValueError('Expected the four Stage17 nonzero Higgs-real components')
    mu = np.asarray(trajectory.mu_gev, dtype=float)
    if (mu.ndim != 1 or mu.size < 5 or mu.size % 2 != 1 or
        not np.isfinite(mu).all() or np.any(mu <= 0) or
        not np.all(np.diff(mu) < 0)):
        raise ValueError('EFT1 trajectory needs odd >=5 strictly descending positive save scales')
    t = np.log(mu)
    f1, f2 = frozen_seed_flavor_contractions(masses,y1,y2)
    source = np.zeros((len(components),mu.size,3,3),dtype=complex)
    sample_quartics=[]
    for k in range(mu.size):
        state = trajectory.state_at_index(k)
        if state.representation.shared_scalar or (state.representation.d_s1,state.representation.d_s2,state.representation.alpha)!=(2,2,-1):
            raise ValueError('Stage18 EFT1 trajectory is not an ordinary B/C(-1) doublet theory')
        if not np.isclose(float(state.mu_gev),mu[k],rtol=1e-10,atol=1e-8):
            raise ValueError('EFT1 trajectory state scale mismatch')
        l2 = complex(state.lambdaHHdagS2S2)
        l1 = complex(state.lambdaHHdagS1barS1bar)
        if not np.isfinite([l2.real,l2.imag,l1.real,l1.imag]).all():
            raise ValueError('Nonfinite extra quartic along EFT1 trajectory')
        sample_quartics.append({'mu_gev':float(mu[k]), 'lambdaHHdagS2S2':[l2.real,l2.imag],
                                'lambdaHHdagS1barS1bar':[l1.real,l1.imag]})
        for j,component in enumerate(components):
            source[j,k] = component.evaluate(l2,l1,f1,f2)
    loop_factor = 16*np.pi**2
    integrals = simpson(source,x=t,axis=1)/loop_factor
    trapezoids = trapezoid(source,x=t,axis=1)/loop_factor
    errors = integrals-trapezoids
    if not np.isfinite(integrals).all():
        raise ValueError('Integrated Wilson tensor is nonfinite')
    if not np.allclose(integrals,integrals.transpose(0,2,1),rtol=1e-10,atol=1e-25):
        raise ValueError('Integrated Wilson tensor lost Majorana flavour symmetry')
    rows = []
    for j,component in enumerate(components):
        rows.append({'higgs_real_indices':list(component.higgs_pair),
                     'integrated_delta_C_ijab_gev_inverse':_encode(integrals[j]),
                     'quadrature_simpson_minus_trapezoid_gev_inverse':_encode(errors[j]),
                     'coefficient_y1':component.analytic[0],
                     'coefficient_y2':component.analytic[1]})
    return {'status':'ExtraEFT1LLHHTensorSourceIntegrated',
            'source':'Stage17 PL tree-seed scalar-pair beta, Stage16 running EFT1 quartics',
            'scales_gev':{'mu_F':float(mu[0]),'mu_S':float(mu[-1])},
            'eft1_samples':int(mu.size),
            'eft1_source_quartics':sample_quartics,
            'loop_order_of_source_insertion':1,
            'heavy_mass_basis':'positive diagonal masses; PL Yukawa products conjugated',
            'eft1_wilson_seed_frozen_at_mu_F':True,
            'extra_source_only':True,
            'full_eft1_wilson_anomalous_dimension_implemented':False,
            'weinberg_operator_projection_verified':False,
            'scalar_threshold_matching_verified':False,
            'extra_physical_c5_at_mu_s':None,
            'extra_neutrino_mass_low_ev':None,
            'higgs_real_components':rows,
            'complete_two_loop_prediction':False,
            'note':'Numerical leading insertion of certified extra-scalar quartic source into tree PL LLSS Wilson coefficients, with running EFT1 quartics. Not full coupled Wilson running, and real-component coefficients must not be identified with Weinberg C5 without a calibrated projection and threshold matching.'}


def run_stage18_model(model: str, config: Mapping[str,Any],
                      uv_rgbeta: Mapping[str,Any], eft_rgbeta: Mapping[str,Any],
                      stage17: Mapping[str,Any], *, n_save: int = 17) -> dict[str,Any]:
    """Run the actual existing UV + EFT1 ODE layers, then source integration."""
    if n_save < 5 or n_save > 129 or n_save % 2 != 1:
        raise ValueError('n_save must be odd and within [5,129] for Simpson quadrature')
    from validation.rge.background.GeneralT3CoupledUV import construct_uv_state
    from validation.rge.background.GeneralT3CoupledUV import (
        _threshold_scales,_guard_running_hierarchy,_validate_payload)
    from Numerical.Pipeline import run_renormalisable_t3_trajectory
    from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
    parsed = compile_stage17_sources(model,stage17)
    state=construct_uv_state(model,config)
    scales=_threshold_scales(config,state)
    _validate_payload(uv_rgbeta,'UV',model)
    _validate_payload(eft_rgbeta,'EFT1',model)
    path=run_renormalisable_t3_trajectory(
        state,uv_rgbeta,eft_rgbeta,
        mu_fermion_threshold_gev=scales.mu_f,
        mu_scalar_threshold_gev=scales.mu_s,
        uv_save_scales_gev=np.geomspace(state.mu_gev,scales.mu_f,9),
        eft1_save_scales_gev=np.geomspace(scales.mu_f,scales.mu_s,n_save),
        rtol=3e-8,atol=3e-12,
    )
    masses_report=_guard_running_hierarchy(path,scales)
    heavy=_heavy_mass_basis_data(path.uv_threshold_state,
            offdiagonal_atol=1e-10,imaginary_atol=1e-10,
            takagi_residual_rtol=1e-10,takagi_residual_atol=1e-10)
    result=integrate_source_over_eft1(parsed,path.eft1,heavy.masses_gev,heavy.y1,heavy.y2)
    result.update({'model':model,'uv_nfev':int(path.uv.nfev),
                   'eft1_nfev':int(path.eft1.nfev),
                   'running_masses_gev':masses_report,
                   'three_lepton_flavors':True,
                   'heavy_flavors':3,'source_matching_validation':'Stage17 source report',
                   'mass_basis_residual':float(heavy.takagi_residual)})
    return result

# Selected extra-quartic tensor and scalar-pair source
# Experimental B/C(-1) extra-quartic contribution to EFT1 LLSS -> Weinberg RGE.
# 
# The real basis is (Re H1,Im H1,Re H2,Im H2,
#                    Re S1_1,Im S1_1,Re S1_2,Im S1_2,
#                    Re S2_1,Im S2_1,Re S2_2,Im S2_2).
# The quartic potential convention is V4 = lambda_abcd phi_a phi_b phi_c phi_d/4!.
# Only the scalar-pair term (not a complete EFT1 Wilson beta or matching) is
# calculated, with the existing tree-level Matchete PL Wilson seed. No beta or
# C5 is inserted into the production numerical trajectory.

ACTIVE_RGBETA = ('lambdaHHdagS2S2', 'lambdaHHdagS1barS1bar')
ACTIVE_MAT = ('lambdaT3ExtraQ020020I1', 'lambdaT3ExtraQ020200I1')
HIGGS_REAL_INDICES = (1, 2, 3, 4)


def _real_fields():
    return sp.symbols('r1:13', real=True)


def extra_potential_polynomial(*, include_s2: bool = True,
                               include_s1: bool = True) -> sp.Expr:
    """Use certified T=(delta delta + exchange)/2 or eps-eps tensor.

    λ here is RGBeta's potential coefficient, not Matchete's Lagrangian
    parameter.  The Stage15 source check identified λ_M = -λ_RGBeta.
    """
    r = _real_fields()
    z = tuple((r[2*k] + sp.I*r[2*k+1])/sp.sqrt(2) for k in range(6))
    h, s1, s2 = z[:2], z[2:4], z[4:6]
    lam_s2, lam_s1 = (sp.Symbol(x) for x in ACTIVE_RGBETA)
    monomials = []
    if include_s2:
        # Hbar Hbar S2 S2: P_abcd Hbar_a Hbar_b S2_c S2_d
        mono = (sp.conjugate(h[0])*s2[0] + sp.conjugate(h[1])*s2[1])**2
        monomials.append(lam_s2*mono + sp.conjugate(lam_s2*mono))
    if include_s1:
        # Hbar Hbar S1bar S1bar: eps_12=+1, project symmetrically.
        mono = (sp.conjugate(h[0])*sp.conjugate(s1[1]) -
                sp.conjugate(h[1])*sp.conjugate(s1[0]))**2
        monomials.append(lam_s1*mono + sp.conjugate(lam_s1*mono))
    return sp.expand(sum(monomials, sp.S.Zero))


def real_quartic_entries(*, include_s2: bool = True,
                         include_s1: bool = True) -> dict[tuple[int,int,int,int], sp.Expr]:
    """Exact symmetric fourth derivatives of V4; indices are one-based."""
    r = _real_fields()
    expression = extra_potential_polynomial(include_s2=include_s2,
                                            include_s1=include_s1)
    if expression == 0:
        return {}
    polynomial = sp.Poly(expression, *r)
    result = {}
    for exponents, coefficient in polynomial.terms():
        index = tuple(k+1 for k, power in enumerate(exponents) for _ in range(power))
        if len(index) != 4:
            raise ValueError('Unexpected degree in quartic potential')
        factor = sp.prod(sp.factorial(power) for power in exponents)
        result[index] = sp.simplify(coefficient*factor)
    return {key:val for key,val in result.items() if val != 0}


def extra_scalar_pair_component(quartic: Mapping[tuple[int,int,int,int],sp.Expr],
                                wilson, i: int, j: int, a: int, b: int) -> sp.Expr:
    """Exact extra scalar-pair term from the implemented master tensor RGE.

    Master equation: -1/2 Σ_{σ(a,b),c,d}(2 gauge - lambda_abcd) C_ijcd.
    Only its delta-lambda piece is evaluated here; no gauge/yukawa terms change.
    """
    total = sp.S.Zero
    for aa,bb in ((a,b),(b,a)):
        for c in range(1,13):
            for d in range(1,13):
                key = tuple(sorted((aa,bb,c,d)))
                tensor_value = quartic.get(key, sp.S.Zero)
                if tensor_value != 0:
                    total += tensor_value * wilson(i,j,c,d)/2
    return sp.factor(sp.expand(total))


def _expr_to_input(expr: sp.Expr) -> str:
    return sp.sstr(sp.factor(expr))


def _assert_linear_in_quartics(expr: sp.Expr) -> bool:
    """Treat barred and unbarred λ as independent formal variables."""
    atoms = []
    for name in ACTIVE_RGBETA:
        symbol = sp.Symbol(name)
        atoms.extend([symbol, sp.conjugate(symbol)])
    independent = sp.symbols('p0:4')
    p = sp.expand(expr.xreplace(dict(zip(atoms, independent))))
    poly = sp.Poly(p, *independent)
    return poly.total_degree() <= 1 and poly.coeff_monomial(1) == 0


def _classify_flavor(expr: sp.Expr) -> list[str]:
    names = []
    for symbol in sp.symbols('y1 y2'):
        if expr.has(symbol) or expr.has(sp.conjugate(symbol)):
            names.append(str(symbol))
    return names


def calculate_extra_eft1_mixing(model: str, seed: Mapping[str, Any],
                                eft1_rgbeta: Mapping[str, Any],
                                source_convention: Mapping[str, Any]) -> dict[str, Any]:
    """Export exact extra-quartic scalar-pair beta for Weinberg real components."""
    if model not in ('B_m1','C_m1'):
        raise ValueError('Only B/C alpha=-1 supported')
    if source_convention.get('status') != 'SourceLagrangianConventionDerived' or not source_convention.get('source_checks_passed'):
        raise ValueError('Missing certified Stage15 quartic convention')
    certified = {(x['model'], x['rgbeta_coupling']):x
                 for x in source_convention.get('results',[])}
    for coupling in ACTIVE_RGBETA:
        c=certified.get((model,coupling))
        if c is None or c.get('relative_sign') != -1 or c.get('requires_complex_conjugation') is not False:
            raise ValueError(f'Uncertified field/sign convention: {coupling}')
    if seed.get('Level') != 1 or seed.get('IntegratedFields') != ['F'] or seed.get('ActiveHeavyFields') != ['S1','S2']:
        raise ValueError('EFT1 tree Wilson seed is not F -> SM+S1+S2')
    meta = eft1_rgbeta.get('metadata',{})
    if eft1_rgbeta.get('status') != 'Success' or any(meta.get(k)!=v for k,v in {
        'dS1':2,'dS2':2,'dF':1 if model=='B_m1' else 3,'alpha':-1,
        'IntegratedField':'F'}.items()):
        raise ValueError('EFT1 RGBeta metadata disagreement')
    if 'report_betas' not in eft1_rgbeta or not all(x in eft1_rgbeta['report_betas'] for x in ACTIVE_RGBETA):
        raise ValueError('Missing scalar-EFT RG beta functions for active quartics')
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import build_eft1_wilson_tensor
    wilson = build_eft1_wilson_tensor(seed,d_s1=2,d_s2=2,chirality='PL',
                                      lepton_indices=(1,2),project_operator_symmetry=True)
    if not wilson.entries:
        raise ValueError('No projected PL EFT1 Wilson tensor')
    quartic = real_quartic_entries()
    rows=[]
    for a,b in combinations_with_replacement(HIGGS_REAL_INDICES, 2):
        expr = extra_scalar_pair_component(quartic,wilson,1,2,a,b)
        if expr == 0:
            continue
        if not _assert_linear_in_quartics(expr):
            raise ValueError('Nonlinear quartic dependence in scalar-pair beta')
        rows.append({'higgs_real_indices':[a,b],
                     'beta_16pi2_expression':_expr_to_input(expr),
                     'yukawa_families':_classify_flavor(expr)})
    if not rows:
        raise ValueError('No nonzero Weinberg scalar-pair mixing found')
    all_yuk = set(sum((x['yukawa_families'] for x in rows),[]))
    if all_yuk != {'y1','y2'}:
        raise ValueError(f'Expected both y1^2 and y2^2 EFT1 Wilson sectors; got {all_yuk}')
    return {
        'status':'ExtraEFT1ScalarPairMixingDerived',
        'model':model,
        'source':'Matchete EFT1 PL tree seed plus RGBeta potential invariants and project master psi2phi2 tensor RGE',
        'operator':'PL two-lepton/two-real-scalar tensor C_ijab; i,j represent the two SU(2) components of one lepton generation',
        'quartic_potential':'lambda_abcd real scalar fourth derivatives of V4; V4=-L4',
        'source_convention':'lambda_Matchete=-lambda_RGBeta, same named scalar field basis',
        'master_rge_term':'delta_beta_ijab^(1) = (1/2) sum_swap(a,b),c,d delta_lambda_abcd C_ijcd',
        'quartic_real_nonzero_components':len(quartic),
        'pl_wilson_seed_terms':sum(t.get('Chirality')=='PL' for t in seed.get('TreeWilsonTerms',[])),
        'nonzero_weinberg_real_components':len(rows),
        'components':rows,
        'full_eft1_wilson_running_implemented':False,
        'scalar_threshold_extra_matching_implemented':False,
        'extra_low_energy_neutrino_mass':None,
        'complete_two_loop_result':False,
        'limitation':'Only extra quartic-dependent scalar-pair anomalous-dimension term. No full flavor Wilson ODE or scalar-threshold finite matching is included.',
    }


def run_file(model: str, seed: Path, eft: Path, convention: Path) -> dict:
    return calculate_extra_eft1_mixing(model,
        json.loads(Path(seed).read_text(encoding='utf-8-sig')),
        json.loads(Path(eft).read_text(encoding='utf-8-sig')),
        json.loads(Path(convention).read_text(encoding='utf-8-sig')))

# Selected extra Wilson source projection and normalization contract
# Stage 19: certified projection of the *selected* Stage 18 EFT1 LLHH source.
# 
# Three independent checks precede numerical transport:
#  (1) exact SU(2) completion from the full Matchete PL seed agrees with
#      the production Weinberg real-field tensor (including its /4 convention);
#  (2) Stage17's mixed-lepton source agrees with the exact completed tensor;
#  (3) the production direct-running C12->C5 coefficient agrees with its
#      established Weinberg-tensor anomalous dimension.
# 
# Only the single-insertion extra-quartic source is transported. Homogeneous
# EFT1 Wilson mixing, finite scalar matching, and complete two-loop physics are
# not computed. This module does not alter any production matching artifact.

HIGGS = (1, 2, 3, 4)
LEPTONS = (1, 2)
STAGE18_STATUS = 'ExtraEFT1LLHHTensorSourceIntegrated'


def _analytic_mixed_template() -> dict[tuple[int,int], complex]:
    """Production polynomial: kappa*(nu*H0-e*H+)**2, C=d^4/4.

    H+=(phi1+i phi2)/sqrt(2), H0=(phi3+i phi4)/sqrt(2).
    For lepton SU2 pair (nu,e), C_{12,ab} is -kappa/4 times
    (1,i,i,-1) on (13,14,23,24).
    """
    return {(1, 3): -.25+0j, (1, 4): -.25j,
            (2, 3): -.25j, (2, 4): .25+0j}


def _parse_scalar(expression: str) -> sp.Expr:
    names=('MF','y1','y2','lambdaT3','lambdaHHdagS2S2','lambdaHHdagS1barS1bar')
    symbols={n:sp.Symbol(n, nonzero=True) if n=='MF' else sp.Symbol(n) for n in names}
    return sp.sympify(expression, locals={**symbols,'conjugate':sp.conjugate,
                                         'sqrt':sp.sqrt,'log':sp.log, 'I':sp.I})


def verify_production_c5_normalization(wilson_rge: Mapping[str,Any],
                                       final_weinberg: Mapping[str,Any]) -> dict[str, Any]:
    """Cross-check established tensor beta against final direct-running C5.

    The production final adapter takes one-generation C12 = conjugate(y1)*
    conjugate(y2)/MF. The expression's log coefficient must match the
    Weinberg-subspace beta_kappa exactly (without its 1/16pi2).
    """
    info=wilson_rge.get('weinberg_subspace_validation',{})
    direct=final_weinberg.get('direct_running_contribution',{})
    if (wilson_rge.get('status')!='Success' or
        not info.get('matches_weinberg_subspace') or
        final_weinberg.get('status')!='Success' or
        not final_weinberg.get('combined',{}).get('ready_for_physical_majorana_numerics') or
        direct.get('manifestly_symmetric_under_pq') is not True):
        raise ValueError('Existing Weinberg tensor or final C5 certificate is unavailable')
    beta=info.get('beta_kappa_16pi2')
    raw=direct.get('raw_expression')
    if not isinstance(raw,str) or raw.count('C12[p,q]')!=1 or not isinstance(beta,str):
        raise ValueError('Unrecognised direct C12 running expression')
    if not ('log(MS/MF)' in raw):
        raise ValueError('Expected production matching log(MS/MF)')
    text=raw.replace('C12[p,q]','(conjugate(y1)*conjugate(y2)/MF)')
    diff=sp.cancel(sp.expand(_parse_scalar(text)).coeff(sp.log(sp.Symbol('MS')/sp.Symbol('MF',nonzero=True))) - _parse_scalar(beta))
    # The explicit log coefficient is independent of the matching log itself.
    if diff != 0:
        raise ValueError(f'Production direct C5 normalization mismatch: {diff}')
    return {'status':'ProductionDirectC5NormalizationVerified',
            'beta_kappa_16pi2':beta,
            'direct_running_log_coefficient_equals_beta_kappa':True}


def _production_template():
    """Read the actual one-generation Weinberg tensor from production source."""
    from RGE.running.intermediate.tensors.SMTensorBasis import build_sm_eft, build_weinberg_wilson_tensor
    scalars,fermions=build_sm_eft()
    if tuple(fermions.global_index('L',k) for k in LEPTONS)!=(1,2):
        raise ValueError('Unexpected lepton SU2 index ordering')
    if tuple(scalars.block('H').indices)!=HIGGS:
        raise ValueError('Unexpected Higgs real basis ordering')
    template=build_weinberg_wilson_tensor(scalars,fermions,sp.S.One)
    for pair,value in _analytic_mixed_template().items():
        if sp.simplify(template.get((1,2,*pair),0)-sp.sympify(value)) != 0:
            raise ValueError(f'Production Weinberg mixed tensor changed at {pair}')
    return template


def verify_full_seed_weinberg_projection(model:str, wilson_seed:Mapping[str,Any],
                                         stage17:Mapping[str,Any]) -> dict[str,Any]:
    """Check ALL 30 independent (L,L,H,H) components, not just the four mixed.

    This guards against extrapolating the four Stage18 norms into a physical
    Weinberg operator without checking its full SU2 multiplet.
    """
    if model not in ('B_m1','C_m1') or stage17.get('model')!=model or stage17.get('status')!='ExtraEFT1ScalarPairMixingDerived':
        raise ValueError('Missing successful matching Stage17 model certificate')
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import build_eft1_wilson_tensor
    wilson=build_eft1_wilson_tensor(wilson_seed,d_s1=2,d_s2=2,chirality='PL',
                                    lepton_indices=LEPTONS,project_operator_symmetry=True)
    template=_production_template()
    quartic=real_quartic_entries()
    keys=[(i,j,a,b) for i,j in combinations_with_replacement(LEPTONS,2)
          for a,b in combinations_with_replacement(HIGGS,2)]
    data={k:extra_scalar_pair_component(quartic,wilson,*k) for k in keys}
    reference=(1,2,1,3)
    if sp.simplify(template.get(reference,0))==0 or sp.simplify(data[reference])==0:
        raise ValueError('Reference extra Weinberg component absent')
    beta=sp.factor(sp.cancel(data[reference]/template[reference]))
    mismatches={}
    for key in keys:
        residual=sp.cancel(sp.expand(data[key]-beta*template.get(key,0)))
        if sp.simplify(residual)!=0:
            mismatches[','.join(map(str,key))]=sp.sstr(residual)
    if mismatches:
        raise ValueError('Extra EFT1 scalar-pair beta NOT pure Weinberg: '+str(mismatches))
    actual_rows={tuple(row['higgs_real_indices']):_parse_scalar(row['beta_16pi2_expression'])
                 for row in stage17.get('components',[])}
    if len(actual_rows)!=4 or set(actual_rows)!=set(_analytic_mixed_template()):
        raise ValueError('Stage17 mixed-lepton components do not match Weinberg support')
    for pair,expr in actual_rows.items():
        if sp.simplify(expr-data[(1,2,*pair)])!=0:
            raise ValueError(f'Stage17 tensor component disagrees with full seed at {pair}')
    return {'status':'FullExtraWeinbergTensorProjectionVerified',
            'model':model,'independent_components_verified':len(keys),
            'mixed_components_matched_to_stage17':4,
            'beta_kappa_16pi2_expression':sp.sstr(beta),
            'all_component_residuals_zero':True,
            'template':'RGE.running.intermediate.tensors.SMTensorBasis.build_weinberg_wilson_tensor(kappa=1)',
            'normalization':'C_ijab=(1/4)*partial_i partial_j partial_a partial_b [kappa*(nu*H0-e*H+)**2]'}


def _decode_matrix(payload:Any) -> np.ndarray:
    if not isinstance(payload,Mapping):
        raise ValueError('Missing Wilson component matrix')
    m=np.asarray(payload['real'],dtype=float)+1j*np.asarray(payload['imag'],dtype=float)
    if m.shape!=(3,3) or not np.isfinite(m).all() or not np.allclose(m,m.T,rtol=1e-10,atol=1e-40):
        raise ValueError('Invalid complex-symmetric 3x3 Wilson matrix')
    return m


def project_stage18_integral(stage18:Mapping[str,Any], model:str,
                             certificate:Mapping[str,Any],
                             normalization:Mapping[str,Any]) -> tuple[np.ndarray,dict[str,Any]]:
    """Extract *selected-source* delta K by SU2-template least squares.

    Need all four complex components and an independent full 30-component
    symbolic certificate. The normalized projection is based on the actual
    production Weinberg tensor; the result is NOT a complete matching C5.
    """
    if (stage18.get('status')!=STAGE18_STATUS or stage18.get('model')!=model or
        stage18.get('extra_source_only') is not True or
        stage18.get('eft1_wilson_seed_frozen_at_mu_F') is not True or
        stage18.get('full_eft1_wilson_anomalous_dimension_implemented') is not False):
        raise ValueError('Unrecognised Stage18 single-insertion source')
    if (certificate.get('status')!='FullExtraWeinbergTensorProjectionVerified' or
        certificate.get('model')!=model or
        certificate.get('independent_components_verified')!=30 or
        certificate.get('all_component_residuals_zero') is not True or
        normalization.get('status')!='ProductionDirectC5NormalizationVerified'):
        raise ValueError('Full-tensor and physical normalization certificates required')
    rows=stage18.get('higgs_real_components',[])
    if len(rows)!=4:
        raise ValueError('Expected exactly four mixed Higgs components')
    observed={}
    for row in rows:
        key=tuple(row['higgs_real_indices'])
        if key in observed:
            raise ValueError('Repeated Higgs real component')
        observed[key]=_decode_matrix(row['integrated_delta_C_ijab_gev_inverse'])
    template=_analytic_mixed_template()
    if set(observed)!=set(template):
        raise ValueError('Stage18 Higgs support differs from certified Weinberg tensor')
    denom=sum(abs(t)**2 for t in template.values())
    delta=sum(np.conj(t)*observed[k] for k,t in template.items())/denom
    delta=(delta+delta.T)/2
    total=sum(np.linalg.norm(v,'fro')**2 for v in observed.values())**.5
    residual=sum(np.linalg.norm(observed[k]-t*delta,'fro')**2 for k,t in template.items())**.5
    relative=residual/max(total,1e-300)
    if relative>2e-8 or (total>0 and residual>1e-38+2e-8*total):
        raise ValueError(f'Integrated tensor failed complex Weinberg phase/sign test: relative={relative:.6g}')
    return delta, {'status':'IntegratedExtraWeinbergSourceProjected',
                   'model':model,'component_count':4,
                   'projection_relative_residual':float(relative),
                   'extra_delta_kappa_norm_gev_inverse':float(np.linalg.norm(delta,'fro')),
                   'loop_order_statement':'one-loop LLSS-source insertion; O(hbar^2) when extra quartics are radiatively generated from zero',
                   'scalar_threshold_projection':'tree-level LLHH survives removing S1/S2, finite scalar matching omitted',
                   'complete_eft1_wilson_running':False,
                   'complete_two_loop_prediction':False}


def encode_matrix(m: np.ndarray, *, unit: str) -> dict[str,Any]:
    z=np.asarray(m,dtype=complex)
    if z.shape!=(3,3) or not np.isfinite(z).all():
        raise ValueError('Nonfinite or incorrectly shaped output matrix')
    return {'real':z.real.tolist(),'imag':z.imag.tolist(),
            'frobenius_norm':float(np.linalg.norm(z,'fro')),'unit':unit}

# Selected-source saved-evidence verification and frozen-log versus time-resolved integration.
from validation.rge.wilson import FixedOrderWilsonReference as direct
from validation.rge.background import ContinuousScalarReference as continuous
from validation.matching import ReferenceContracts as neutrino

ROOT = continuous.ROOT
MODELS = ('B_-1', 'C_-1')
STAGE_NAMES = {'B_-1': 'B_m1', 'C_-1': 'C_m1'}
FORMAT = 't3-bc-extra-quartic-selected-wilson-sequential-candidate-v1'
STATUS = 'SelectedBCExtraQuarticSourceTransportedOnFullScalarEFT1'
DEFAULT_OUTPUT_ID = 'bc_extra_wilson_sequential_v1'
DIRECT_OUTPUT_ID = direct.DEFAULT_OUTPUT_ID
LOOP_FACTOR = 16.0 * math.pi**2
ACTIVE_QUARTICS = ('lambdaHHdagS2S2', 'lambdaHHdagS1barS1bar')


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError('B/C selected extra Wilson: '+message)


def digest(path: Path) -> str:
    path = Path(path)
    require(path.is_file(), 'missing source '+str(path))
    return sha256(path.read_bytes()).hexdigest()


def sources(model: str) -> dict[str, Path]:
    require(model in MODELS, 'only B_-1 and C_-1 supported')
    stage = STAGE_NAMES[model]
    match, rge = direct.model_sources(model)
    tag = continuous.model_tag(model)
    return {
        'stage17': ROOT/'output/general_t3_stage17'/f'{stage}_extra_eft1_scalar_pair_beta.json',
        'stage19': ROOT/'output/general_t3_stage19'/f'{stage}_selected_extra_weinberg_transport.json',
        'seed': ROOT/f'output/full/hypercharge/T3_{model[0]}_alpha_m1/data/eft1_after_F_wilson_seed.json',
        'matching': match,
        'wilson_rge': rge,
        'eft1_beta': continuous.BETA_DIR/f'{tag}_eft1_quadratic_live_rgbeta.json',
    }


def _sym(expression: str) -> sp.Expr:
    return sp.sympify(expression, locals={
        'conjugate': sp.conjugate, 'sqrt': sp.sqrt,
        'I': sp.I, 'MF': sp.Symbol('MF'),
    })


def certify_saved_selected_source(model: str, stage17: Mapping[str, Any],
                                  stage19: Mapping[str, Any], seed: Mapping[str, Any],
                                  wilson: Mapping[str, Any],
                                  matched: Mapping[str, Any]) -> tuple[dict, dict]:
    """Reject a source whose four components or saved full-tensor certificate changed.

    Stage19 previously checked all 30 independent SU(2) components. We verify
    the current four Stage17 expressions *exactly*, not only a status field.
    This is a reuse of the saved certificate, NOT a new full tensor audit.
    """
    stage_name = STAGE_NAMES[model]
    require(stage17.get('model')==stage_name and
            stage17.get('status')=='ExtraEFT1ScalarPairMixingDerived' and
            stage17.get('source_convention')==
            'lambda_Matchete=-lambda_RGBeta, same named scalar field basis' and
            stage17.get('full_eft1_wilson_running_implemented') is False,
            model+': invalid saved Stage17 scalar-pair source')
    require(seed.get('Level')==1 and seed.get('IntegratedFields')==['F'] and
            seed.get('ActiveHeavyFields')==['S1','S2'] and
            wilson.get('status')=='Success' and matched.get('status')=='Success',
            model+': fermion-threshold matching artifacts changed')
    require(stage19.get('status')=='SelectedExtraWeinbergSourceTransported' and
            stage19.get('model')==stage_name and
            stage19.get('full_coupled_eft1_wilson_evolution_implemented') is False and
            stage19.get('finite_scalar_matching_implemented') is False and
            stage19.get('complete_two_loop_result') is False,
            model+': unexpected Stage19 source status or completeness')
    certificate = stage19.get('projection_certificate',{})
    require(certificate.get('status')=='FullExtraWeinbergTensorProjectionVerified' and
            certificate.get('model')==stage_name and
            certificate.get('independent_components_verified')==30 and
            certificate.get('mixed_components_matched_to_stage17')==4 and
            certificate.get('all_component_residuals_zero') is True,
            model+': missing full SU(2) projection certificate')
    expected = _sym(certificate['beta_kappa_16pi2_expression'])
    template = _analytic_mixed_template()
    rows = stage17.get('components',[])
    require(isinstance(rows,list) and len(rows)==4 and
            stage17.get('nonzero_weinberg_real_components')==4,
            model+': Stage17 component inventory changed')
    observed = {}
    for row in rows:
        pair = tuple(row['higgs_real_indices'])
        require(pair not in observed and isinstance(row['beta_16pi2_expression'],str),
                model+': repeated or invalid Stage17 component')
        observed[pair] = _sym(row['beta_16pi2_expression'])
    require(set(observed)==set(template), model+': Stage17 Higgs-real tensor support changed')
    for pair, value in template.items():
        require(sp.simplify(observed[pair]-sp.sympify(value)*expected)==0,
                model+': Stage17 source differs from certified full tensor at '+str(pair))
    # Check against the current authoritative hierarchical direct C5 normalization,
    # not merely the earlier Stage19 report text.
    now = verify_production_c5_normalization(wilson,matched)
    historic = stage19.get('normalization_certificate',{})
    require(historic.get('status')=='ProductionDirectC5NormalizationVerified' and
            historic.get('direct_running_log_coefficient_equals_beta_kappa') is True and
            sp.simplify(_sym(historic['beta_kappa_16pi2'])-
                        _sym(now['beta_kappa_16pi2']))==0,
            model+': saved and current direct normalization do not agree')
    return certificate, now


@dataclass(frozen=True)
class EFT1TrajectoryView:
    """Read-only Stage18-compatible view of the native general-scalar trajectory."""
    mu_gev: np.ndarray
    states: tuple[Any,...]
    def state_at_index(self, index: int) -> Any:
        return self.states[index]




def selected_source_integral(model: str, stage17: Mapping[str,Any],
                             certificate: Mapping[str,Any], normalization: Mapping[str,Any],
                             view: EFT1TrajectoryView,
                             masses: np.ndarray, y1:np.ndarray,y2:np.ndarray) -> tuple[np.ndarray,dict,dict]:
    """Reuse Stage18 component integration and Stage19 SU2 projection unchanged."""
    components=compile_stage17_sources(STAGE_NAMES[model],stage17)
    stage18=integrate_source_over_eft1(components,view,masses,y1,y2)
    stage18['model']=STAGE_NAMES[model]
    correction, projection=project_stage18_integral(stage18,STAGE_NAMES[model],
                                                     certificate,normalization)
    return neutrino.validated_c5(correction),stage18,projection


def frozen_selected_source(model: str, stage17: Mapping[str,Any],
                           certificate: Mapping[str,Any], normalization: Mapping[str,Any],
                           view: EFT1TrajectoryView,
                           masses:np.ndarray,y1:np.ndarray,y2:np.ndarray) -> np.ndarray:
    """Independent constant-quartic control using the same verified source tensor."""
    components=compile_stage17_sources(STAGE_NAMES[model],stage17)
    f1,f2=frozen_seed_flavor_contractions(masses,y1,y2)
    first=view.states[0]
    matrices={c.higgs_pair:c.evaluate(first.lambdaHHdagS2S2,
              first.lambdaHHdagS1barS1bar,f1,f2) for c in components}
    template=_analytic_mixed_template()
    denom=sum(abs(v)**2 for v in template.values())
    beta=sum(np.conj(v)*matrices[k] for k,v in template.items())/denom
    return neutrino.validated_c5(beta*math.log(view.mu_gev[-1]/view.mu_gev[0])/LOOP_FACTOR)


