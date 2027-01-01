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
from Numerical.matching.ScalarMatching import (check_rotation, match_scalar_threshold,
    symmetric3, scalar_gauge_ward_residuals, scalar_potential_threshold)
from Numerical.matching.mass_basis.ScalarMassBasis import n_real, special_kind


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




from Numerical.matching.CartesianBoundary import prepare_cartesian_boundary


def evolve_existing_smeft(c5: np.ndarray, b_npz: dict, bmeta: dict,
                          *, mu_s: float, mu_low: float, rtol: float=1e-8,
                          atol: float=1e-11) -> dict:
    """CALL the repository's established one-loop full-flavour SMEFT runner."""
    sm,y=_load_sm({**b_npz, **bmeta})
    if not (0<mu_low<=mu_s):
        raise ValueError('SMEFT low scale must satisfy 0 < mu_low <= MS')
    boundary=FinalSMBoundaryState(mu_s, SMNumericalState(**sm, **y))
    result=run_matched_smeft(boundary,c5,mu_low,rtol=rtol,atol=atol)
    return {'c5_low':symmetric3(result.K,'low-scale C5'),
            'ye_low':result.ye, 'nfev':result.nfev,'solver_success':result.solver_success,
            'running_sm_parameters':{'gY':result.gY,'g2':result.g2,
                 'g3':result.g3,'lambdaH':result.lambdaH}}


def evaluate_endpoint(w, wa, b, ba, *, mu_low: float=173., mode: str='rge_improved',
                      vev: float=246.22, allow_projection_residual: bool=False,
                      match_only: bool=False) -> tuple[dict, dict]:
    """Calculate a validated EFT1 endpoint without reading or writing files.

    Returns the report and named array groups used by the saved-output adapter.
    File checksums are deliberately excluded from this in-memory result.
    """
    if w.get('format') != W_FORMAT or b.get('format') != B_FORMAT:
        raise ValueError('Unexpected Wilson/background endpoint format')
    model,mf,ms=_contract(w,b)
    n=n_real(model)
    for name,arr,shape in (('mass_squared_gev2_ms',ba.get('mass_squared_gev2_ms'),(n,n)),
                           ('R_wilson_from_background',ba.get('R_wilson_from_background'),(n,n))):
        if arr is None or np.shape(arr)!=shape:raise ValueError(f'{name}: expected shape {shape}')
    check_rotation(ba['R_wilson_from_background'],n)
    if list(b.get('scalar_background_real_labels',())) and len(b['scalar_background_real_labels'])!=n:
        raise ValueError('B scalar background component labels incomplete')
    if list(w.get('scalar_source_real_labels',())) and len(w['scalar_source_real_labels'])!=n:
        raise ValueError('A source scalar labels incomplete')
    required=('C_psi2phi2_ms',)
    for key in required:
        if key not in wa:raise ValueError(f'A full Wilson endpoint missing {key}')
    for key in ('quartic_real_full_ms','ye','yu','yd'):
        if key not in ba:raise ValueError(f'B full background endpoint missing {key}')
    wc=wa['C_psi2phi2_ms']
    if wc.shape[-2:]!=(4+n,4+n):
        raise ValueError('A scalar count differs from B scalar background')
    ward={'status':'not_supplied_not_certified'}
    if 'scalar_gauge_generators_full' in ba:
        ward=scalar_gauge_ward_residuals(ba['quartic_real_full_ms'],
                  ba['mass_squared_gev2_ms'],ba['scalar_gauge_generators_full'])
        ward['status']='checked_source_supplied_generators'
        if not ward['passed']:
            raise ValueError('Scalar quadratic/quartic Ward check failed on B-supplied generators')
    elif b.get('gauge_ward_certified') is True:
        raise ValueError('B claims gauge Ward certification without the generators')
    tree=wa.get('C_psi2phi2_tree_mf')
    strict_ms=wa.get('C_psi2phi2_ms_strict_1loop')
    if mode=='strict_one_loop':
        if (strict_ms is None or w.get('strict_1loop_endpoint_at_ms') is not True
                or not isinstance(w.get('strict_1loop_origin'),str)
                or not w['strict_1loop_origin'].strip()):
            raise ValueError('Strict mode needs A one-loop-truncated FULL endpoint at MS with explicit strict_1loop_endpoint_at_ms and strict_1loop_origin')
    separately=wa.get('C5_EFT1_ms')
    hard=wa.get('C5_independent_finite_at_MS')
    if hard is not None and w.get('finite_hard_ms_kind')!='independent_finite_only':
        raise ValueError('Hard MS terms must be independently computed finite terms, not old logs')
    if w.get('finite_hard_ms_kind')=='legacy_direct_leading_log':
        raise ValueError('Duplicate fixed-order log is forbidden')
    channel_names=tuple(b.get('quartic_channel_names',()))
    strict_ref=w.get('strict_background_reference','MS')
    if strict_ref not in ('MF','MS') or b.get('strict_background_reference','MS')!=strict_ref:
        raise ValueError('Incompatible strict reference scales')
    use_mf=mode=='strict_one_loop' and strict_ref=='MF'
    if use_mf:
        if 'mass_squared_full_mf' not in ba or 'quartic_real_full_mf' not in ba:
            raise ValueError('MF strict reference requires explicit MF mass and quartic tensors')
        if channel_names or 'quartic_real_channels_ms' in ba:
            raise ValueError('MF reference channels must be supplied in the MF basis; MS channels cannot substitute')
        if not np.allclose(ba['R_wilson_from_background'],np.eye(n),atol=1e-12,rtol=0):
            raise ValueError('MF strict reference currently requires a common fixed scalar coordinate basis')
        mass_ref=ba['mass_squared_full_mf']
        if mass_ref.shape!=(n+4,n+4):
            raise ValueError('Expected full MF mass-squared tensor')
        mass_ref=mass_ref[4:,4:]
        quartic_ref=ba['quartic_real_full_mf']
    else:
        mass_ref=ba['mass_squared_gev2_ms']
        quartic_ref=ba['quartic_real_full_ms']
    threshold=match_scalar_threshold(full_wilson_ms=wc,
             full_wilson_tree_mf=tree,
             full_wilson_strict_ms=strict_ms,
             lepton_indices=np.asarray(w['lepton_indices'],dtype=int),
             higgs_indices=np.asarray(w['higgs_source_indices'],dtype=int),
             heavy_indices=np.asarray(w['heavy_source_indices'],dtype=int),
             scalar_mass2_background=mass_ref,
             full_quartic_ms=quartic_ref,
             R_wilson_from_background=ba['R_wilson_from_background'],
             mu_s=ms,mode=mode,separately_supplied_c5_ms=separately,
             independent_hard_c5=hard,
             full_quartic_channels=ba.get('quartic_real_channels_ms'),
             channel_names=channel_names,
             enforce_pure_weinberg=not allow_projection_residual)
    potential=scalar_potential_threshold(ba['quartic_real_full_ms'],ba['mass_squared_gev2_ms'],ms)
    apply_potential=b.get('apply_scalar_potential_threshold',False)
    if type(apply_potential) is not bool: raise ValueError('Invalid scalar potential matching flag')
    b_smeft=b
    if apply_potential:
        if max(potential['higgs_axis_relative_residual'])>1e-8 or ward.get('passed') is not True:
            raise ValueError('Applying potential threshold requires verified source-provided scalar gauge Ward check')
        b_smeft=dict(b,sm_couplings_at_ms=dict(b['sm_couplings_at_ms']))
        b_smeft['sm_couplings_at_ms']['lambdaH']+=potential['delta_lambdaH']
    potential['lambdaH_shift_applied_to_smeft']=apply_potential
    potential['higgs_mass_shift_applied_to_vev']=False
    ml=_scalar_float(mu_low,'mu_low')
    v=_scalar_float(vev,'vev')
    if not (0<ml<=ms and 0<v<1000):raise ValueError('Invalid low scale or vev')
    final=threshold['c5_smeft_at_ms']
    if match_only:
        low={'c5_low':final.copy(),'nfev':0,'solver_success':None,
             'running_sm_parameters':{},'smeft_running_performed':False}
    else:
        low=evolve_existing_smeft(final,ba,b_smeft,mu_s=ms,mu_low=ml)
        low['smeft_running_performed']=True
    c5low=low['c5_low']
    from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix
    from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix
    from Numerical.observables.Neutrinos import calculate_neutrino_observables
    mass = numerical_neutrino_mass_matrix(c5low, vev_gev=v)
    ye = ba['ye'] if match_only else low['ye_low']
    flavour_mass = charged_lepton_mass_basis_matrix(mass, ye)
    obs = calculate_neutrino_observables(flavour_mass)
    if not np.isfinite(obs.takagi_residual) or obs.takagi_residual > 1e-7:
        raise ValueError('Takagi diagonalisation failed')
    singular = np.sort(np.linalg.svd(mass, compute_uv=False))*1e9
    if not np.allclose(singular, np.sort(obs.masses_ev), rtol=1e-9,
                       atol=1e-12*float(max(singular))):
        raise ValueError('Inconsistent Takagi and singular-value spectra')
    m2 = threshold['masses2_gev2']
    U = threshold['bubble']['eigenvectors']
    quality={'synthetic_fixture':bool(w.get('synthetic_fixture',False)),
             'wilson_adm_certified':bool(w.get('wilson_adm_certified',False)),
             'wilson_dim5_closure_certified':bool(w.get('wilson_dim5_closure_certified',False)),
             'scalar_operator_inventory_certified':bool(b.get('scalar_operator_inventory_certified',False)),
             'native_matchete_rgbeta_normalization_certified':bool(b.get('native_matchete_rgbeta_normalization_certified',False)),
             'signed_GammaCC_to_Weyl_certified':bool(w.get('signed_GammaCC_to_Weyl_certified',False)),
             'complete_finite_scalar_matching_certified':False,
             'physical_neutrino_mass_certified':False,
             'low_scale_running_performed':low['smeft_running_performed'],
             'weinberg_projection_pure':max(threshold['rge_input_C5_residual'],
                          threshold['scalar_bubble_projection_residual'])<=1e-8}
    arrays = {
        'scalar_mass_basis.npz': dict(
            mass_squared_background_gev2=ba['mass_squared_gev2_ms'],
            R_wilson_from_background=ba['R_wilson_from_background'],
            mass_squared_eigenvalues_gev2=m2,U_background_from_mass_eigen=U),
        'C5_smeft_at_MS.npz': dict(
            C5_EFT1_MS=threshold['c5_eft1'],
            C5_EFT1_MS_rge_improved_reference=threshold['c5_eft1_rge_improved'],
            C5_scalar_bubble_MS=threshold['c5_scalar_bubble'],
            C5_independent_finite_MS=threshold['c5_independent_hard'],
            C5_SMEFT_MS=final),
        'C5_smeft_low.npz': dict(C5_SMEFT_low=c5low,
            m_nu_GeV=mass,mass_singular_values_eV=singular,
            ye=ye,m_nu_charged_basis_GeV=flavour_mass,pmns_abs=obs.pmns_abs),
    }
    if threshold['channel_c5']:
        arrays['C5_per_quartic_channel.npz'] = {
            f'channel_{i:03d}':a for i,a in enumerate(threshold['channel_c5'].values())}
    pair_meta=[]
    for pair in threshold['bubble']['pair_data']:
        pair_meta.append({**{key:val for key,val in pair.items() if key!='projected_c5'},
                          'C5_pair':array_dump(pair['projected_c5'])})
    manifest={'format':RESULT_FORMAT,'model':model,'status':'NumericalCandidateNotCertified',
              'matching_context_id':w['matching_context_id'],'matched_seed_id':w['matched_seed_id'],
              'lagrangian_source_id':w['lagrangian_source_id'],
              'input_stage':'supplied_EFT1_endpoint_at_MS',
              'executed_stages':['joint_scalar_bubble'] + ([] if match_only else ['SMEFT_running']) + ['observables'],
              'observables':{'scale_gev':ms if match_only else ml,
                             'ordering':obs.ordering,'masses_ev':obs.masses_ev.tolist(),
                             'pmns_abs':obs.pmns_abs.tolist(),
                             'dm21_ev2':obs.delta_m21_sq_ev2,
                             'dm31_ev2':obs.delta_m31_sq_ev2,
                             'dm32_ev2':obs.delta_m32_sq_ev2,
                             'takagi_residual':obs.takagi_residual},
              'scalar_gauge_ward_diagnostic':ward,
              'threshold_order':['UV','all_fermions_out_at_MF','EFT1_full_dim5_running',
                                 'all_scalar_eigenstates_out_together_at_MS','SMEFT_one_loop_weinberg'],
              'mu_f_gev':mf,'mu_s_gev':ms,'mu_low_gev':ml,'vev_gev':v,
              'scheme':'MSbar','counting_mode':mode,'quartic_convention':Q_CONVENTION,
              'wilson_convention':W_CONVENTION,
              'scalar_mass_origin':b['scalar_mass_origin'],
              'scalar_mass_kind':special_kind(model),
              'scalar_basis_ids':{'A':w['scalar_basis_id'],
                                  'B':b.get('background_scalar_basis_id')},
              'scalar_source_real_labels':w.get('scalar_source_real_labels'),
              'scalar_background_real_labels':b.get('scalar_background_real_labels'),
              'n_real_heavy_scalars':n,'eigenmasses_gev':np.sqrt(m2).tolist(),
              'single_scalar_threshold':True,'scalar_eigenstates_integrated_out':n,
              'all_unordered_eigenstate_pairs_included':threshold['bubble']['pair_count'],
              'c5_contributions':{'already_evolved_EFT1_C5':array_dump(threshold['c5_eft1']),
                   'one_loop_scalar_bubble':array_dump(threshold['c5_scalar_bubble']),
                   'other_independent_finite_hard':array_dump(threshold['c5_independent_hard'])},
              'C5_SMEFT_at_MS':array_dump(final),
              'C5_SMEFT_at_low':array_dump(c5low),
              'm_nu_GeV':array_dump(mass),'mass_singular_values_eV':singular.tolist(),
              'matching_residuals':{'already_evolved_C5':threshold['rge_input_C5_residual'],
                       'strict_C5_one_loop_truncated':threshold['strict_c5_projection_residual'],
                       'finite_scalar_bubble':threshold['scalar_bubble_projection_residual']},
              'normalization_and_status':quality,
              'finite_contributions':{'heavy_scalar_pair_bubble':'implemented_conditional',
                         'independent_hard_MS':'supplied' if hard is not None else 'absent',
                         'other_one_loop_scalar_diagrams':'uncomputed',
                         'scalar_wavefunction_EOM_schemewise':'uncomputed',
                         'other_dim5_classes_at_MS':'not_included_in_bubble'},
              'rge_bookkeeping':{'C5_EFT1_already_evolved':True,
                        'C5_EFT1_order_source':threshold['c5_eft1_power_counting_source'],
                        'strict_C5_one_loop_truncated_endpoint_used':mode=='strict_one_loop',
                        'unexpanded_B_running_quartic_mass_inputs_at_MS':not use_mf,
                        'scalar_threshold_background_reference':'MF' if use_mf else 'MS',
                        'old_LLSS_to_C5_direct_leading_log_added_again':False,
                        'bubble_LLSS_source':threshold['bubble_Wilson_order_source'],
                        'strict_one_loop_requires_MF_orderzero':True},
              'SMEFT_running':{'performed':low['smeft_running_performed'],
                              'backend':'Numerical.running.SMEFT',
                              'nfev':low['nfev'],'success':low['solver_success'],
                              'sm_at_low':low['running_sm_parameters']},
              'quartic_channel_names':list(threshold['channel_c5']),
              'pair_contributions':pair_meta,
              'unresolved':[
                   'Canonical signed Matchete GammaCC -> full Weyl Wilson factor (A)',
                   'Matchete/RGBeta complete quartic/mass tensor numerical dictionary (A/B)',
                   'Complete EFT1 dim5 ADM and other operator classes (A)',
                   'Independent complete MS one-loop diagrams/wavefunction/EOM terms',
                   'Realistic EWSB-resummed split spectrum projects to exact SU2 Weinberg only up to higher-dimension terms',
                   'Only computed C5 at fixed v, not pole neutrino masses']}
    manifest['scalar_potential_threshold_MS']=potential
    if 'finite_fermion_llss' in w:
        manifest['finite_fermion_llss']=w['finite_fermion_llss']
    # Tree LLHH vanishes in an exact Z2-odd T3 sector. At O(hbar),
    # a one-loop LLSS boundary followed by a one-loop scalar matching or
    # LLSS->LLHH mixing is O(hbar²). Do not conflate strict and resummed.
    if tree is not None:
        tree_hh=tree[:,:,:4,:4] if tree.shape[:2]==(6,6) and w.get('higgs_source_indices')==list(range(4)) else None
        if tree_hh is not None:
            manifest['loop_order_accounting']={'tree_LLHH_zero':bool(np.max(abs(tree_hh))==0),
                'one_loop_LLSS_used_in_strict_scalar_bubble':False if mode=='strict_one_loop' else None,
                'one_loop_LLSS_can_feed_RGE_improved_C5':True,
                'complete_native_matching_certified':False}
    if 'scalar_quartic_basis' in w:
        manifest['scalar_quartic_basis']=w['scalar_quartic_basis']
    if 'fermion_mass_rotation_mf' in w:
        manifest['fermion_mass_rotation_mf']=w['fermion_mass_rotation_mf']
    if 'uv_running' in w:
        manifest['uv_running'] = w['uv_running']
    if w.get('eft1_flow') == 'dynamic_scalar':
        manifest['scalar_running'] = {
            'heavy_eigenvalues_gev2_MF':np.linalg.eigvalsh(ba['mass_squared_full_mf'][4:,4:]).tolist(),
            'heavy_eigenvalues_gev2_MS':np.linalg.eigvalsh(ba['mass_squared_gev2_ms']).tolist(),
            'hhss_norm_MF':float(np.linalg.norm(ba['quartic_real_full_mf'][:4,:4,4:,4:])),
            'hhss_norm_MS':float(np.linalg.norm(ba['quartic_real_full_ms'][:4,:4,4:,4:]))}
    if w.get('fermion_matching') == 't3_triangle':
        exact,leading = wa['C5_UV_exact'],wa['C5_UV_leading']
        def relative(a,b):
            return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-100))
        manifest['triangle_check'] = {
            'scope':'Fixed-order integral at shared reference inputs, separate from running.',
            'C5_hard_MF':array_dump(wa['C5_hard_MF']),
            'C5_hard_strict_reference':array_dump(wa.get('C5_hard_strict_reference',wa['C5_hard_MF'])),
            'UV_leading_vs_exact':relative(leading,exact),
            'strict_vs_UV_leading':relative(final,leading) if mode=='strict_one_loop' else None,
            'strict_vs_UV_exact':relative(final,exact) if mode=='strict_one_loop' else None}
        if 'triangle_closure_residual' in wa:
            manifest['triangle_check']['fixed_background_closure_residual']=float(wa['triangle_closure_residual'])
            manifest['triangle_check']['maximum_scalar_to_fermion_mass_ratio']=float(wa['triangle_max_mass_ratio'])
            manifest['triangle_check']['reference_scale']=strict_ref
            keys=('hard','running','scalar','exact','leading')
            per=[wa['C5_triangle_per_fermion_'+key] for key in keys]
            if any(x.ndim!=3 or x.shape[1:]!=(3,3) or x.shape!=per[0].shape or not np.isfinite(x).all() for x in per):
                raise ValueError('Malformed per-fermion triangle decomposition')
            masses=wa['triangle_fermion_masses_gev']
            if masses.shape!=(len(per[0]),) or not np.isfinite(masses).all() or min(masses)<=0:
                raise ValueError('Malformed triangle heavy eigenmasses')
            manifest['triangle_check']['per_fermion']=[
                dict(mass_gev=float(masses[i]),**{key:array_dump(values[i]) for key,values in zip(keys,per)})
                for i in range(len(per[0]))]
        if 'C5_direct_propagators' in ba and strict_ref=='MS':
            manifest['triangle_check']['propagator_vs_spectral'] = relative(
                ba['C5_direct_propagators'],exact)
    return manifest, arrays


def evaluate_cartesian_case(point, *, source_path=None, mu_low=91.1876,
                            mode="rge_improved", vev=246.22, match_only=False):
    """Run the Cartesian boundary and endpoint in memory using the same physics.

    Relative finite-source paths need an explicit configuration path. No saved
    artifacts or file hashes are manufactured by this API.
    """
    from copy import deepcopy
    from hashlib import sha256
    import json
    from pathlib import Path
    cfg = deepcopy(point)
    if "finite_fermion_llss_source" in cfg and source_path is None:
        raise ValueError("Finite LLSS sources require an explicit source_path")
    encoded = json.dumps(cfg, sort_keys=True, separators=(",", ":"), allow_nan=False)
    source_id = sha256(encoded.encode("utf-8")).hexdigest()
    source = Path(source_path) if source_path is not None else Path("point.json").resolve()
    w, wa, b, ba = prepare_cartesian_boundary(cfg, source, source_id)
    return evaluate_endpoint(w, wa, b, ba, mu_low=mu_low, mode=mode, vev=vev,
                             match_only=match_only)


def run_cartesian_case(config, output_dir, *, input_dir=None, mu_low=91.1876,
                       mode="rge_improved", vev=246.22):
    """Run one compact Cartesian input through the common threshold controller.

    On disk handoff is deliberate: retain the saved-source contract and checks.
    For scans and fits use evaluate_cartesian_case instead.
    The result remains conditional; this does not certify native matching.
    """
    from pathlib import Path
    from Numerical.interfaces.Endpoint import prepare
    from Numerical.interfaces.Endpoint import run_case
    output_dir = Path(output_dir)
    inputs = Path(input_dir) if input_dir is not None else output_dir.with_name(output_dir.name + "_inputs")
    if inputs.resolve() == output_dir.resolve() or (inputs.exists() and any(inputs.iterdir())):
        raise FileExistsError("Cartesian input directory must be separate and empty")
    w, b = prepare(config, inputs)
    # The input directory is separate from the result directory.
    return run_case(wilson_manifest=w, background_manifest=b,
                    output_dir=output_dir, mu_low=mu_low, mode=mode, vev=vev,
                    overwrite=False)

# Historical public entrypoints; implementations now belong to input adapters.
from Numerical.interfaces.Endpoint import (
    W_FORMAT, B_FORMAT, RESULT_FORMAT, W_CONVENTION, Q_CONVENTION,
    read_json, digest, array_dump, _load_pair, _scalar_float, _contract,
    _load_sm, run_case, _write_npz,
)
from Numerical.interfaces.Endpoint import prepare
from Numerical.interfaces.RGBetaInputs import (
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
