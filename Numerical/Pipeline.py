"""Sequential numerical controller. UV -> all fermions -> scalar EFT -> all scalars -> SMEFT. Distinct conditional source interfaces retain their original conventions."""
from __future__ import annotations

# Renormalisable common threshold boundaries
# Numerical boundary construction at both physical thresholds.
#
# The verified sequential path is
#
#     UV -> scalar-only EFT after F -> final SM EFT after the scalar threshold.
#
# This module handles the renormalisable numerical boundary and joins the
# authoritative matched C5 onto that SM state for final SM+Weinberg evolution.
from dataclasses import dataclass

import numpy as np

from Numerical.State import SMNumericalState, T3UVState, SharedT3UVState
from Numerical.State import (
    SharedT3IntermediateScalarState,
    T3IntermediateScalarState,
)
from Numerical.running.SMEFT import SMWeinbergInitialConditions
from Numerical.matching.ScalarMatching import match_scalar_threshold


IntermediateScalarState = T3IntermediateScalarState | SharedT3IntermediateScalarState


@dataclass(frozen=True)
class ScalarThresholdDiagnostic:
    """Running scalar mass information at one intermediate-EFT scale."""

    mu_gev: float
    shared_scalar: bool
    mass_squared_gev2: tuple[float, ...]
    masses_gev: tuple[float, ...]

    @property
    def minimum_mass_gev(self) -> float:
        return float(min(self.masses_gev))

    @property
    def maximum_mass_gev(self) -> float:
        return float(max(self.masses_gev))

    @property
    def degenerate(self) -> bool:
        if len(self.masses_gev) < 2:
            return True
        return bool(
            np.allclose(
                self.masses_gev,
                self.masses_gev[0],
                rtol=1.0e-10,
                atol=0.0,
            )
        )


@dataclass(frozen=True)
class FinalSMBoundaryState:
    """Renormalisable SM state immediately below the scalar threshold."""

    mu_gev: float
    sm: SMNumericalState

    def validated(self) -> "FinalSMBoundaryState":
        mu = float(self.mu_gev)

        if not np.isfinite(mu) or mu <= 0.0:
            raise ValueError("mu_gev must be finite and positive.")

        return FinalSMBoundaryState(
            mu_gev=mu,
            sm=self.sm.validated(),
        )


def _positive_scalar_mass(
    name: str,
    mass_squared_gev2: float,
) -> float:
    value = float(mass_squared_gev2)

    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite.")

    if value <= 0.0:
        raise ValueError(
            f"{name} must be positive to define a physical scalar threshold; "
            f"got {value} GeV^2."
        )

    return float(np.sqrt(value))


def scalar_threshold_masses(
    state: IntermediateScalarState,
) -> ScalarThresholdDiagnostic:
    """Return physical running scalar masses at the current threshold scale."""

    state = state.validated()

    if isinstance(state, SharedT3IntermediateScalarState):
        mass = _positive_scalar_mass("mSSq", state.mSSq)

        return ScalarThresholdDiagnostic(
            mu_gev=float(state.mu_gev),
            shared_scalar=True,
            mass_squared_gev2=(float(state.mSSq),),
            masses_gev=(mass,),
        )

    mass1 = _positive_scalar_mass("mS1Sq", state.mS1Sq)
    mass2 = _positive_scalar_mass("mS2Sq", state.mS2Sq)

    return ScalarThresholdDiagnostic(
        mu_gev=float(state.mu_gev),
        shared_scalar=False,
        mass_squared_gev2=(
            float(state.mS1Sq),
            float(state.mS2Sq),
        ),
        masses_gev=(mass1, mass2),
    )


def build_final_sm_boundary(
    intermediate_state: IntermediateScalarState,
    *,
    matching_scale_gev: float | None = None,
) -> FinalSMBoundaryState:
    """Build the renormalisable final-SM boundary below the scalar threshold."""

    intermediate_state = intermediate_state.validated()

    if matching_scale_gev is None:
        matching_scale = float(intermediate_state.mu_gev)
    else:
        matching_scale = float(matching_scale_gev)

    if not np.isfinite(matching_scale) or matching_scale <= 0.0:
        raise ValueError(
            "matching_scale_gev must be finite and positive."
        )

    if not np.isclose(
        matching_scale,
        intermediate_state.mu_gev,
        rtol=1.0e-12,
        atol=0.0,
    ):
        raise ValueError(
            "The intermediate scalar state must first be evolved to the requested "
            "scalar matching scale before constructing the final SM boundary."
        )

    return FinalSMBoundaryState(
        mu_gev=matching_scale,
        sm=intermediate_state.sm,
    ).validated()


def build_sm_weinberg_initial_conditions(
    boundary: FinalSMBoundaryState,
    c5_matrix: np.ndarray,
) -> SMWeinbergInitialConditions:
    """Join the authoritative matched C5 to the final-SM boundary state."""

    boundary = boundary.validated()

    c5 = np.asarray(c5_matrix, dtype=complex)

    if c5.shape != (3, 3):
        raise ValueError("c5_matrix must be a 3x3 matrix.")

    if not np.all(np.isfinite(c5.real)) or not np.all(
        np.isfinite(c5.imag)
    ):
        raise ValueError("c5_matrix must contain only finite entries.")

    if not np.allclose(
        c5,
        c5.T,
        rtol=1.0e-10,
        atol=1.0e-14,
    ):
        raise ValueError(
            "c5_matrix must be symmetric for the Majorana Weinberg operator."
        )

    sm = boundary.sm

    return SMWeinbergInitialConditions(
        gY=sm.gY,
        g2=sm.g2,
        g3=sm.g3,
        lambdaH=sm.lambdaH,
        ye=np.asarray(sm.ye, dtype=complex).copy(),
        yu=np.asarray(sm.yu, dtype=complex).copy(),
        yd=np.asarray(sm.yd, dtype=complex).copy(),
        K=c5,
    ).validated()


project_after_scalar_threshold = build_final_sm_boundary
build_weinberg_initial_conditions = build_sm_weinberg_initial_conditions
EFT1State = IntermediateScalarState


# First threshold: project out all heavy fermions together.
UVState=T3UVState|SharedT3UVState
IntermediateScalarState=T3IntermediateScalarState|SharedT3IntermediateScalarState
@dataclass(frozen=True)
class FermionThresholdDiagnostic:
    mu_gev:float
    masses_gev:np.ndarray
    @property
    def minimum_mass_gev(self)->float:return float(np.min(self.masses_gev))
    @property
    def maximum_mass_gev(self)->float:return float(np.max(self.masses_gev))
def fermion_threshold_masses(state:UVState)->FermionThresholdDiagnostic:
    state=state.validated();m=np.sort(np.asarray(np.linalg.svd(np.asarray(state.MF,dtype=complex),compute_uv=False),dtype=float))
    if not np.all(np.isfinite(m)) or np.any(m<0):raise ValueError('Invalid fermion singular masses')
    return FermionThresholdDiagnostic(float(state.mu_gev),m)
def build_intermediate_scalar_boundary(uv_state:UVState,*,matching_scale_gev:float|None=None)->IntermediateScalarState:
    uv_state=uv_state.validated()
    scale=float(uv_state.mu_gev if matching_scale_gev is None else matching_scale_gev)
    if not np.isfinite(scale) or scale<=0:raise ValueError('matching_scale_gev must be finite and positive')
    if not np.isclose(scale,uv_state.mu_gev,rtol=1e-12,atol=0):
        raise ValueError('UV state must be evolved to matching scale before projecting EFT1')
    if isinstance(uv_state,SharedT3UVState):
        return SharedT3IntermediateScalarState(mu_gev=scale,representation=uv_state.representation,
            sm=uv_state.sm,**{n:getattr(uv_state,n) for n in ('mSSq','lambdaS','lambda3','lambda4','lambda5')}).validated()
    optional=('lambdaH1Adj','lambdaH2Adj','lambdaS1Adj','lambdaS2Adj','lambda12Adj','lambda12Cross',
        'lambdaHHdagS2S2','lambdaHHdagS1barS1bar','lambdaS1bar2S2bar2',
        'lambdaS1barS2S2bar2','lambdaS1S1bar2S2bar','lambdaHHdagS1barS2barCross')
    general={k:v for k,v in uv_state.general_couplings.items()
        if k.startswith('lambdaT3GeneralQ') or k in
        ('muT3GeneralS1Sq','muT3GeneralS2Sq','muT3GeneralS1S2')}
    return T3IntermediateScalarState(mu_gev=scale,representation=uv_state.representation,sm=uv_state.sm,
        **{n:getattr(uv_state,n) for n in ('mS1Sq','mS2Sq','lambdaS1','lambdaS2','lambdaH1','lambdaH2','lambda12','lambdaT3')},
        **{n:getattr(uv_state,n) for n in optional},general_couplings=general).validated()
fermion_singular_masses=fermion_threshold_masses
project_after_fermion_threshold=build_intermediate_scalar_boundary
EFT1State=IntermediateScalarState


# RGBeta-driven general renormalisable trajectory.
from typing import Any, Mapping
from Numerical.running.Renormalisable import (
    IntermediateScalarRunningResult, run_intermediate_scalar_segment,
    UVRunningResult, run_uv_segment,
)
from Numerical.running.SMEFT import SMWeinbergEvolutionResult, evolve_sm_weinberg


@dataclass(frozen=True)
class T3RenormalisableTrajectory:
    """Complete numerical path through UV and scalar-only renormalisable stages."""

    mu_uv_initial_gev: float
    mu_fermion_threshold_gev: float
    mu_scalar_threshold_gev: float

    uv: UVRunningResult
    fermion_threshold: FermionThresholdDiagnostic
    eft1_initial_state: IntermediateScalarState
    eft1: IntermediateScalarRunningResult
    scalar_threshold: ScalarThresholdDiagnostic
    final_sm_boundary: FinalSMBoundaryState

    @property
    def uv_initial_state(self) -> UVState:
        return self.uv.initial_state

    @property
    def uv_threshold_state(self) -> UVState:
        return self.uv.final_state

    @property
    def intermediate_initial_state(self) -> IntermediateScalarState:
        return self.eft1_initial_state

    @property
    def intermediate(self) -> IntermediateScalarRunningResult:
        return self.eft1

    @property
    def intermediate_threshold_state(self) -> IntermediateScalarState:
        return self.eft1.final_state

    @property
    def eft1_threshold_state(self) -> IntermediateScalarState:
        return self.intermediate_threshold_state


@dataclass(frozen=True)
class T3FullNumericalTrajectory:
    """Renormalisable T3 trajectory plus the final SM+Weinberg segment."""

    renormalisable: T3RenormalisableTrajectory
    c5_at_scalar_threshold: np.ndarray
    weinberg: SMWeinbergEvolutionResult


def _positive_finite_scale(name: str, value: float) -> float:
    result = float(value)

    if not np.isfinite(result) or result <= 0.0:
        raise ValueError(f"{name} must be finite and positive.")

    return result


def _validate_downward_threshold_order(
    mu_uv_initial_gev: float,
    mu_fermion_threshold_gev: float,
    mu_scalar_threshold_gev: float,
) -> tuple[float, float, float]:
    mu_uv = _positive_finite_scale("initial UV scale", mu_uv_initial_gev)
    mu_f = _positive_finite_scale("fermion matching scale", mu_fermion_threshold_gev)
    mu_s = _positive_finite_scale("scalar matching scale", mu_scalar_threshold_gev)

    if not (mu_uv > mu_f > mu_s):
        raise ValueError(
            "Sequential T3 running requires descending explicit scales "
            "mu_UV > mu_F > mu_S."
        )

    return mu_uv, mu_f, mu_s


@dataclass(frozen=True)
class FermionFirstStages:
    """Two evolved segments with the all-fermion boundary between them.

    Concrete state representations belong to the backend (RGBeta or Cartesian).
    The boundary detail is source-defined and can contain matching tensors or
    mass diagnostics; its presence does not certify dimension-five matching.
    """

    uv: Any
    post_f: Any
    boundary: Any
    eft1: Any


def run_fermion_first(initial, *, mu_uv: float, mu_f: float, mu_s: float,
                      run_uv, match_at_f, run_eft1) -> FermionFirstStages:
    """The common UV -> all F out -> scalar EFT stage scheduler.

    Each callback receives its physical scale explicitly. A matched F boundary
    is constructed before the scalar-only RHS is called; no separate S1/S2
    threshold is permitted. Wilson transport and MS matching consume the
    result through their own explicitly specified source contracts.
    """
    mu_uv, mu_f, mu_s = _validate_downward_threshold_order(mu_uv, mu_f, mu_s)
    uv = run_uv(initial, mu_uv, mu_f)
    post_f, boundary = match_at_f(uv, mu_f)
    eft1 = run_eft1(post_f, mu_f, mu_s)
    return FermionFirstStages(uv, post_f, boundary, eft1)


def run_rgbeta_stages(initial_state: UVState, uv_payload: Mapping[str, Any],
                      eft1_payload: Mapping[str, Any], mu_f: float, mu_s: float,
                      *, project, uv_save_scales_gev=None, eft1_save_scales_gev=None,
                      rtol=1e-8, atol=1e-11, method="DOP853",
                      max_step_log=np.inf) -> FermionFirstStages:
    """Adapt validated RGBeta UV and EFT1 states to the common scheduler.

    project(UV state at MF) returns (post-F state, source-specific detail).
    This is a renormalisable transport; it does not invent a Wilson boundary.
    """
    def uv_run(state, start, stop):
        return run_uv_segment(state, uv_payload, stop,
            save_scales_gev=uv_save_scales_gev, rtol=rtol, atol=atol,
            method=method, max_step_log=max_step_log)

    def at_fermion(uv, scale):
        post_f, detail = project(uv.final_state)
        if (not isinstance(post_f, (T3IntermediateScalarState, SharedT3IntermediateScalarState))
                or post_f.representation != uv.final_state.representation
                or not np.isclose(post_f.mu_gev, scale, rtol=1e-12, atol=0)):
            raise ValueError("F projection must preserve the model at MF and remove all heavy fermions")
        return post_f, detail

    def eft_run(state, start, stop):
        return run_intermediate_scalar_segment(state, eft1_payload, stop,
            save_scales_gev=eft1_save_scales_gev, rtol=rtol, atol=atol,
            method=method, max_step_log=max_step_log)

    return run_fermion_first(initial_state, mu_uv=initial_state.mu_gev,
        mu_f=mu_f, mu_s=mu_s, run_uv=uv_run, match_at_f=at_fermion,
        run_eft1=eft_run)


def run_matched_smeft(boundary: FinalSMBoundaryState, c5: np.ndarray,
                      mu_low: float, *, rtol=1e-8, atol=1e-11) -> SMWeinbergEvolutionResult:
    """Continue an already scalar-matched C5, without adding any EFT1 logs.

    Accept the common MS endpoint from either an explicit joint scalar
    matching or a supplied symbolic C5. Equal scales are supported for the
    historical saved endpoint interface. A UV or LLSS tensor is not valid C5.
    """
    mu_low = _positive_finite_scale("low-energy scale", mu_low)
    if mu_low > boundary.mu_gev:
        raise ValueError("SMEFT low scale must satisfy 0 < mu_low <= MS")
    initial = build_sm_weinberg_initial_conditions(boundary, c5)
    return evolve_sm_weinberg(initial, boundary.mu_gev, mu_low, rtol=rtol, atol=atol)


def run_renormalisable_t3_trajectory(
    initial_state: UVState,
    uv_rgbeta_payload: Mapping[str, Any],
    eft1_rgbeta_payload: Mapping[str, Any],
    *,
    mu_fermion_threshold_gev: float,
    mu_scalar_threshold_gev: float,
    uv_save_scales_gev: (
        np.ndarray | list[float] | tuple[float, ...] | None
    ) = None,
    eft1_save_scales_gev: (
        np.ndarray | list[float] | tuple[float, ...] | None
    ) = None,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
    method: str = "DOP853",
    max_step_log: float = np.inf,
) -> T3RenormalisableTrajectory:
    """Run UV -> scalar-only intermediate -> SM renormalisable evolution."""

    initial_state = initial_state.validated()

    mu_uv, mu_f, mu_s = _validate_downward_threshold_order(
        initial_state.mu_gev,
        mu_fermion_threshold_gev,
        mu_scalar_threshold_gev,
    )

    def project(uv_state):
        diagnostic = fermion_threshold_masses(uv_state)
        return build_intermediate_scalar_boundary(uv_state, matching_scale_gev=mu_f), diagnostic

    stages = run_rgbeta_stages(initial_state, uv_rgbeta_payload, eft1_rgbeta_payload,
        mu_f, mu_s, project=project, uv_save_scales_gev=uv_save_scales_gev,
        eft1_save_scales_gev=eft1_save_scales_gev, rtol=rtol, atol=atol,
        method=method, max_step_log=max_step_log)
    uv, intermediate_initial, fermion_diagnostic, intermediate = (
        stages.uv, stages.post_f, stages.boundary, stages.eft1)

    intermediate_threshold_state = intermediate.final_state
    scalar_diagnostic = scalar_threshold_masses(intermediate_threshold_state)

    final_sm_boundary = build_final_sm_boundary(
        intermediate_threshold_state,
        matching_scale_gev=mu_s,
    )

    return T3RenormalisableTrajectory(
        mu_uv_initial_gev=mu_uv,
        mu_fermion_threshold_gev=mu_f,
        mu_scalar_threshold_gev=mu_s,
        uv=uv,
        fermion_threshold=fermion_diagnostic,
        eft1_initial_state=intermediate_initial,
        eft1=intermediate,
        scalar_threshold=scalar_diagnostic,
        final_sm_boundary=final_sm_boundary,
    )


def continue_with_weinberg_running(
    trajectory: T3RenormalisableTrajectory,
    c5_matrix: np.ndarray,
    mu_low_gev: float,
    *,
    rtol: float = 1.0e-8,
    atol: float = 1.0e-11,
) -> T3FullNumericalTrajectory:
    """Attach matched C5 and run the final SM+Weinberg segment."""

    mu_low = _positive_finite_scale("low-energy scale", mu_low_gev)
    mu_matching = trajectory.mu_scalar_threshold_gev

    if mu_low >= mu_matching:
        raise ValueError(
            "Low-energy Weinberg running requires mu_low < mu_S."
        )

    result = run_matched_smeft(trajectory.final_sm_boundary, c5_matrix, mu_low,
                                rtol=rtol, atol=atol)

    return T3FullNumericalTrajectory(
        renormalisable=trajectory,
        c5_at_scalar_threshold=np.asarray(c5_matrix, dtype=complex).copy(),
        weinberg=result,
    )


def run_with_endpoint_c5(initial_state: UVState, uv_rgbeta_payload: Mapping[str, Any],
                         eft1_rgbeta_payload: Mapping[str, Any], *,
                         mu_f: float, mu_s: float, mu_low: float, c5_at_ms,
                         uv_save_scales_gev=None, eft1_save_scales_gev=None,
                         rtol=1e-8, atol=1e-11, method="DOP853",
                         max_step_log=np.inf) -> T3FullNumericalTrajectory:
    """Full trajectory with a supplied final-C5 evaluator at the common MS.

    c5_at_ms receives the renormalisable trajectory and returns the already
    scalar-matched 3x3 coefficient. This route never adds a scalar bubble or
    explicitly evolves an EFT1 Wilson tensor: source matching/logs are the
    evaluator's responsibility. Use run_sequential for explicit F/Wilson/S
    matching instead. No physical source certification is inferred.
    """
    _validate_downward_threshold_order(initial_state.mu_gev, mu_f, mu_s)
    if not 0 < _positive_finite_scale("low-energy scale", mu_low) < mu_s:
        raise ValueError("Require mu_UV > mu_F > mu_S > mu_low > 0")
    trajectory = run_renormalisable_t3_trajectory(
        initial_state, uv_rgbeta_payload, eft1_rgbeta_payload,
        mu_fermion_threshold_gev=mu_f, mu_scalar_threshold_gev=mu_s,
        uv_save_scales_gev=uv_save_scales_gev, eft1_save_scales_gev=eft1_save_scales_gev,
        rtol=rtol, atol=atol, method=method, max_step_log=max_step_log)
    c5 = np.asarray(c5_at_ms(trajectory), dtype=complex)
    return continue_with_weinberg_running(trajectory, c5, mu_low, rtol=rtol, atol=atol)


@dataclass(frozen=True)
class FermionMatchedBoundary:
    """Explicit all-fermion matching result at MF, in canonical EFT1 coordinates.

    The source must provide the full dimension-five master tensor, including
    inherited LLHH; placing a tree-only LLSS tensor here is an approximation.
    """
    state: IntermediateScalarState
    basis: Any
    wilson: np.ndarray
    source: str


@dataclass(frozen=True)
class ScalarMatchingBackground:
    """Full heavy real-scalar quadratic form and SM boundary at common MS.

    The quartic tensor is taken from the supplied EFT1 samples at MS, not
    from an independently chosen scalar potential. The rotation maps the
    background into the Wilson source basis.
    """
    mass_squared: np.ndarray
    rotation: np.ndarray
    sm_boundary: FinalSMBoundaryState
    source: str


@dataclass(frozen=True)
class SequentialResult:
    uv: UVRunningResult
    fermion_matching: FermionMatchedBoundary
    scalar_eft: IntermediateScalarRunningResult
    wilson_running: dict
    scalar_matching: dict
    smeft: SMWeinbergEvolutionResult
    mass_matrix_gev: np.ndarray
    observables: Any
    status: str
    sources: dict


def run_sequential(*, initial_state: UVState,
                   uv_rgbeta_payload: Mapping[str, Any],
                   eft1_rgbeta_payload: Mapping[str, Any],
                   mu_f: float, mu_s: float, mu_low: float,
                   match_fermions, eft1_couplings, scalar_background,
                   save_points: int = 11, rtol: float = 1e-8,
                   atol: float = 1e-11, wilson_atol: float = 1e-18,
                   vev_gev: float = 246.22) -> SequentialResult:
    """One source-driven UV -> all F -> scalar EFT -> all S -> SMEFT engine.

    Required source adapters:
      match_fermions(UV state at MF) -> FermionMatchedBoundary
      eft1_couplings(EFT1 running result, F boundary) -> (scales, Couplings)
      scalar_background(EFT1 state at MS, F boundary) -> ScalarMatchingBackground

    These are the physical source dictionaries/evaluators, not alternative ODE
    drivers. The actual Wilson evolution uses the existing seven-term master
    RGE and the common scalar threshold uses the existing real-scalar bubble.
    The latter is a conditional quartic-pair contribution, not a claim of
    complete finite one-loop matching. No externally supplied physics is
    inferred, and the result is always labelled conditional.

    The current interface is RGE-improved; strict fixed-order matching needs
    a separately supplied consistently truncated endpoint (see run_case).
    """
    from Numerical.running.Wilson import TensorBasis, evolve
    from Numerical.observables.Neutrinos import (neutrino_mass_from_c5,
        charged_lepton_mass_basis_matrix, calculate_neutrino_observables)

    mu_uv, mu_f, mu_s = _validate_downward_threshold_order(
        initial_state.mu_gev, mu_f, mu_s)
    mu_low = _positive_finite_scale("low-energy scale", mu_low)
    if not mu_low < mu_s:
        raise ValueError("Require mu_UV > mu_F > mu_S > mu_low > 0")
    if not isinstance(save_points, int) or not 2 <= save_points <= 201:
        raise ValueError("Require 2..201 saved scale points")
    if not isinstance(initial_state, T3UVState):
        raise ValueError("Sequential tensor adapter supports ordinary two-scalar T3 models")
    sources = {}
    def project(uv_state):
        boundary = match_fermions(uv_state)
        if not isinstance(boundary, FermionMatchedBoundary):
            raise TypeError("Fermion adapter must return FermionMatchedBoundary")
        post_f = boundary.state.validated()
        if (not isinstance(post_f, T3IntermediateScalarState)
                or post_f.representation != uv_state.representation
                or not np.isclose(post_f.mu_gev, mu_f, rtol=1e-12, atol=0)):
            raise ValueError("F matching must return the same model at the common MF, with no heavy fermions")
        if not isinstance(boundary.source, str) or not boundary.source.strip():
            raise ValueError("Fermion matching requires explicit source provenance")
        basis = boundary.basis
        rep = post_f.representation
        heavy = 2*(rep.d_s1 + rep.d_s2)
        if (not isinstance(basis, TensorBasis) or basis.ns != 4+heavy
                or tuple(basis.higgs) != (0, 1, 2, 3)):
            raise ValueError("Require all heavy real components, with the four Higgs components first")
        sources["fermion_matching"] = boundary.source
        return post_f, boundary

    stages = run_rgbeta_stages(initial_state, uv_rgbeta_payload, eft1_rgbeta_payload,
        mu_f, mu_s, project=project,
        uv_save_scales_gev=np.geomspace(mu_uv, mu_f, save_points),
        eft1_save_scales_gev=np.geomspace(mu_f, mu_s, save_points),
        rtol=rtol, atol=atol)
    uv, post_f, boundary, eft = stages.uv, stages.post_f, stages.boundary, stages.eft1
    basis = boundary.basis
    heavy = 2*(post_f.representation.d_s1 + post_f.representation.d_s2)
    sample_scales, samples = eft1_couplings(eft, boundary)
    sample_scales = np.asarray(sample_scales, dtype=float)
    if (sample_scales.ndim != 1 or len(sample_scales) < 2
            or not np.isclose(sample_scales[0], mu_s, rtol=1e-12, atol=0)
            or not np.isclose(sample_scales[-1], mu_f, rtol=1e-12, atol=0)):
        raise ValueError("Provide actual EFT1 coupling samples at both thresholds, in ascending order")
    wrun = evolve(basis, boundary.wilson, mu_f, mu_s, sample_scales,
                  samples, points=save_points, rtol=rtol, atol=wilson_atol)
    background = scalar_background(eft.final_state, boundary)
    if not isinstance(background, ScalarMatchingBackground):
        raise TypeError("Scalar adapter must return ScalarMatchingBackground")
    if not isinstance(background.source, str) or not background.source.strip():
        raise ValueError("Scalar threshold requires explicit source provenance")
    sources["scalar_matching"] = background.source
    if not np.isclose(background.sm_boundary.mu_gev, mu_s, rtol=1e-12, atol=0):
        raise ValueError("Scalar threshold SM boundary must be at the common MS")
    if np.shape(background.mass_squared) != (heavy, heavy):
        raise ValueError("All heavy scalar components must be integrated out together")
    # samples are in ascending scale order, and the first sample is exactly MS.
    threshold = match_scalar_threshold(
        full_wilson_ms=wrun["final"], lepton_indices=np.asarray(basis.leptons),
        higgs_indices=np.asarray(basis.higgs),
        heavy_indices=np.arange(4, basis.ns),
        scalar_mass2_background=background.mass_squared,
        R_wilson_from_background=background.rotation,
        full_quartic_ms=np.asarray(samples[0].quartic).real,
        mu_s=mu_s, mode="rge_improved")
    smeft = run_matched_smeft(FinalSMBoundaryState(mu_s, background.sm_boundary.sm),
                               threshold["c5_smeft_at_ms"],
                               mu_low, rtol=rtol, atol=atol)
    mass = charged_lepton_mass_basis_matrix(
        neutrino_mass_from_c5(smeft.K, vev_gev=vev_gev), smeft.ye)
    obs = calculate_neutrino_observables(mass)
    if obs.takagi_residual > 1e-7:
        raise RuntimeError("Takagi decomposition failed in sequential pipeline")
    return SequentialResult(uv, boundary, eft, wrun, threshold, smeft,
                            mass, obs, "conditional_source_driven_not_full_one_loop_certified",
                            sources)




# Historical public entrypoints; implementations now belong to input adapters.
from Numerical.sources.Endpoint import (
    W_FORMAT, B_FORMAT, RESULT_FORMAT, W_CONVENTION, Q_CONVENTION,
    read_json, digest, array_dump, _load_pair, _scalar_float, _contract,
    _load_sm, evolve_existing_smeft, run_case, _write_npz,
)
from Numerical.sources.CartesianInputs import prepare
from Numerical.sources.RGBetaInputs import (
    REP, _UV_FIELDS, _SM_NAMES, _MATRIX_NAMES, _load, _model_representation,
    _baseline, _read_complex, _override_value, initial_state, _encode,
    _state_values, load_canonical_general_exports, run, main, CHANNEL_NAMES,
    decode, encode, construct_c5_from_kernels, explicit_matching_main,
)

if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["explicit-kernels"]:
        raise SystemExit(explicit_matching_main(sys.argv[2:]))
    raise SystemExit(main())
