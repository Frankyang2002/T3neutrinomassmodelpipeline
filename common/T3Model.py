# This file gives the python definition for T3 representations 
# and is used across different files, we standardise the convention here


from __future__ import annotations

import re
from dataclasses import dataclass
from fractions import Fraction

FormalT3Dimensions = tuple[int, int, int] # For separate scalar fields
SharedScalarDimensions = tuple[int, int] # For same scalar fields

T3_CLASSES: dict[str, FormalT3Dimensions] = {
    "A": (1, 3, 2),
    "B": (2, 2, 1),
    "C": (2, 2, 3),
    "D": (3, 1, 2),
    "E": (3, 3, 2),
}

SMOKE = [("B", -1), ("C", -1), ("A", 0), ("D", -2), ("E", 0)]


def encode_alpha(alpha: int) -> str:
    """Convert negative integers to ones that work in wolfram
    Eg: -5 = m5, 5 = p5."""
    return f"m{abs(alpha)}" if alpha < 0 else f"p{alpha}"


def _supported_su2_dimension(dimension: int) -> bool:
    """Return whether one SU(2) irrep dimension is in current production scope."""
    return 1 <= dimension <= 3


def _positive_su2_dimension(dimension: int) -> bool:
    """Return whether a dimension can label a finite SU(2) irrep."""
    return dimension >= 1


def _scalar_can_couple_to_lepton_and_fermion(
    scalar_dimension: int,
    fermion_dimension: int,
) -> bool:
    """Check the SU(2) dimension condition for an L-F-S Yukawa interaction.
    dS = dF pm 1 condition"""
    return abs(scalar_dimension - fermion_dimension) == 1


def _scalar_pair_contains_triplet(
    d_s1: int,
    d_s2: int,
) -> bool:
    """Check whether S1 x S2 contains the integer-spin J=1 channel to make triplets"""
    j1 = (d_s1 - 1) / 2
    j2 = (d_s2 - 1) / 2

    return (
        abs(j1 - j2) <= 1 <= j1 + j2
        and float(j1 + j2).is_integer()
    )


def valid_t3_topology_dimensions(d_s1: int, d_s2: int, d_f: int) -> bool:
    """Validate the representation-theory conditions required by the T3 topology.

    Unlike :func:`valid_t3_dimensions`, this does not impose the current
    singlet/doublet/triplet production-support restriction. It is therefore the
    validator used by the explicit ``--force`` path.
    """
    dimensions = (d_s1, d_s2, d_f)

    if not all(_positive_su2_dimension(d) for d in dimensions):
        return False

    if not _scalar_can_couple_to_lepton_and_fermion(d_s1, d_f):
        return False

    if not _scalar_can_couple_to_lepton_and_fermion(d_s2, d_f):
        return False

    return _scalar_pair_contains_triplet(d_s1, d_s2)


def valid_t3_dimensions(d_s1: int, d_s2: int, d_f: int) -> bool:
    """Validate a T3 representation inside the current production support."""
    dimensions = (d_s1, d_s2, d_f)
    return (
        all(_supported_su2_dimension(d) for d in dimensions)
        and valid_t3_topology_dimensions(d_s1, d_s2, d_f)
    )


def valid_shared_scalar_topology_dimensions(d_s: int, d_f: int) -> bool:
    """Validate the topology for one physical scalar used in both T3 scalar roles."""
    return valid_t3_topology_dimensions(d_s, d_s, d_f)


def valid_shared_scalar_dimensions(d_s: int, d_f: int) -> bool:
    """Validate physical dimensions for the supported shared-scalar branch."""
    return d_s == 2 and d_f in (1, 3)


def _su2_irrep_contains_neutral_component(
    dimension: int,
    twice_hypercharge: int,
) -> bool:
    """Return whether an SU(2) irrep contains a state with electric charge Q=0.

    The project uses the convention Q = T3 + Y. For an irrep of dimension
    ``d`` the allowed values of ``2*T3`` are ``-(d-1), -(d-3), ..., d-1``.
    A neutral component therefore exists exactly when ``-2Y`` is one of those
    weights.
    """
    if not _positive_su2_dimension(dimension):
        return False

    highest_twice_t3 = dimension - 1
    return (
        abs(twice_hypercharge) <= highest_twice_t3
        and (highest_twice_t3 - twice_hypercharge) % 2 == 0
    )


def t3_neutral_component_fields(
    d_s1: int,
    d_s2: int,
    d_f: int,
    alpha: int,
) -> tuple[str, ...]:
    """Return the BSM T3 multiplets that contain an electrically neutral state.

    The T3 hypercharges are
      2 Y(S1) = alpha,
      2 Y(S2) = alpha + 2,
      2 Y(F)  = alpha + 1.
    """
    candidates = (
        ("S1", d_s1, alpha),
        ("S2", d_s2, alpha + 2),
        ("F", d_f, alpha + 1),
    )
    return tuple(
        name
        for name, dimension, twice_hypercharge in candidates
        if _su2_irrep_contains_neutral_component(dimension, twice_hypercharge)
    )


def t3_has_neutral_bsm_component(
    d_s1: int,
    d_s2: int,
    d_f: int,
    alpha: int,
) -> bool:
    """Return whether at least one BSM T3 multiplet has a neutral component."""
    return bool(t3_neutral_component_fields(d_s1, d_s2, d_f, alpha))


def neutral_t3_class_points(
    alphas,
    model_classes: tuple[str, ...] = ("A", "B", "C", "D", "E"),
) -> tuple[tuple[str, int], ...]:
    """Return class/alpha points with at least one neutral BSM component."""
    points: list[tuple[str, int]] = []
    for model_class in model_classes:
        if model_class not in T3_CLASSES:
            raise ValueError(f"Unknown T3 model class: {model_class}")
        d_s1, d_s2, d_f = T3_CLASSES[model_class]
        for alpha in alphas:
            if t3_has_neutral_bsm_component(d_s1, d_s2, d_f, alpha):
                points.append((model_class, alpha))
    return tuple(points)


def shared_scalar_formal_dimensions(
    d_s: int,
    d_f: int,
    *,
    force: bool = False,
) -> FormalT3Dimensions:
    """Map physical shared-scalar dimensions (S, F) to formal (S1, S2, F).
    We do not treat the two of them separately but we represent them as separate for calculations
    """
    validator = (
        valid_shared_scalar_topology_dimensions
        if force
        else valid_shared_scalar_dimensions
    )
    if not validator(d_s, d_f):
        if force:
            raise ValueError(
                "Forced shared-scalar dimensions must still form a T3 topology: "
                "positive dimensions with dS=dF±1 and S⊗S containing the triplet."
            )
        raise ValueError(
            "Shared-scalar mode currently supports dS=2 with dF=1 or 3. "
            "Use --force to bypass only this production-support restriction."
        )

    return d_s, d_s, d_f


def physical_dimensions_from_formal(
    d_s1: int,
    d_s2: int,
    d_f: int,
    *,
    shared_scalar: bool = False,
) -> FormalT3Dimensions | SharedScalarDimensions:
    """Return the physical dimension tuple represented by formal T3 data.

    Ordinary T3 has two physical scalars and returns (dS1, dS2, dF).
    Shared-scalar mode has one physical scalar and returns (dS, dF)
    
    We distinguish between the two
    """
    if not shared_scalar:
        return d_s1, d_s2, d_f

    if d_s1 != d_s2:
        raise ValueError(
            "Shared-scalar formal dimensions require dS1 == dS2."
        )

    if not valid_shared_scalar_dimensions(d_s1, d_f):
        raise ValueError(
            "Shared-scalar mode currently supports dS=2 with dF=1 or 3."
        )

    return d_s1, d_f


def identify_t3_class(d_s1: int, d_s2: int, d_f: int) -> str | None:
    """Return the A-E label for matching formal T3 dimensions, if any."""
    dimensions = (d_s1, d_s2, d_f)

    for model_class, known_dimensions in T3_CLASSES.items():
        if dimensions == known_dimensions:
            return model_class

    return None

# Ordinary neutral catalogue and quadratic sectors.
# The charge/representation catalogue is defined once for the entire repository.

DIMS = dict(T3_CLASSES)
SCALAR_DIMS = {k: dims[:2] for k, dims in DIMS.items()}
# Q = T3 + Y, 2Y = alpha + offset. Neutrality implies
# |alpha + offset| <= d - 1 with the appropriate isospin parity.
_bounds = [(1-d-offset, d-1-offset)
           for dims in DIMS.values() for d, offset in zip(dims, (0, 2, 1))]
_points = neutral_t3_class_points(
    range(min(lo for lo, hi in _bounds), max(hi for lo, hi in _bounds)+1),
    tuple(DIMS),
)
ALPHAS = {k: tuple(a for family, a in _points if family == k) for k in DIMS}
ALL_MODELS = tuple(f'{family}_{a:+d}' for family, a in _points)


def _sector(family: str, alpha: int) -> str:
    """Gauge singlets in the holomorphic quadratic potential in this catalogue."""
    d1, d2 = SCALAR_DIMS[family]
    y1, y2 = alpha, alpha + 2
    # For identical commuting fields the invariant must be symmetric.
    if y1 == 0 and d1 % 2:
        return 'self_s1'
    if y2 == 0 and d2 % 2:
        return 'self_s2'
    if d1 == d2 == 2 and y1 + y2 == 0:
        return 'mixed_doublets'
    return 'ordinary'


SECTORS = {f'{k}_{a:+d}': _sector(k, a) for k, a in _points}
MIXED = frozenset(k for k, s in SECTORS.items() if s == 'mixed_doublets')
SELF_S1 = frozenset(k for k, s in SECTORS.items() if s == 'self_s1')
SELF_S2 = frozenset(k for k, s in SECTORS.items() if s == 'self_s2')
SPECIAL = MIXED | SELF_S1 | SELF_S2

# Legacy long / short output directory labels share the canonical representation table.
CLASS_DIMS = T3_CLASSES
LONG = re.compile(r'^T3_dS1_(\d+)_dS2_(\d+)_dF_(\d+)_alpha_([mp])(\d+)$')
SHORT = re.compile(r'^T3-([A-E])-([mp])(\d+)$')


def model_label(ds1: int, ds2: int, df: int, alpha: int) -> str:
    dims = (int(ds1), int(ds2), int(df))
    candidates = [label for label, signature in CLASS_DIMS.items() if dims == signature]
    if len(candidates) != 1:
        raise ValueError(f'Unrecognised or ambiguous T3 representation: {dims}')
    sign = 'm' if int(alpha) < 0 else 'p'
    return f'T3-{candidates[0]}-{sign}{abs(int(alpha))}'


def shorten(name: str) -> str:
    match = SHORT.fullmatch(name)
    if match:
        return name
    match = LONG.fullmatch(name)
    if not match:
        raise ValueError(f'Not a supported T3 model key: {name}')
    ds1, ds2, df = map(int, match.group(1, 2, 3))
    alpha = int(match.group(5)) * (-1 if match.group(4) == 'm' else 1)
    return model_label(ds1, ds2, df, alpha)


def long_name(name: str) -> str:
    match = LONG.fullmatch(name)
    if match:
        shorten(name)  # validate dimensions
        return name
    match = SHORT.fullmatch(name)
    if not match:
        raise ValueError(f'Not a supported T3 model key: {name}')
    label, sign, magnitude = match.groups()
    ds1, ds2, df = CLASS_DIMS[label]
    return f'T3_dS1_{ds1}_dS2_{ds2}_dF_{df}_alpha_{sign}{int(magnitude)}'


def is_model(name: str) -> bool:
    try:
        shorten(name)
        return True
    except ValueError:
        return False



# Exact SU(2) representation identities (independent of backend).

def su2_quadratic_casimir_from_dimension(dimension: int) -> Fraction:
    """Return C2(j)=j(j+1) for the SU(2) irrep of dimension d=2j+1."""
    dimension = int(dimension)

    if dimension < 1:
        raise ValueError("SU(2) representation dimension must be positive.")

    return Fraction(dimension * dimension - 1, 4)


@dataclass(frozen=True)
class CanonicalYukawaLegFactors:
    dF: int
    dS: int
    d_larger: int
    G_scalar: Fraction
    G_lepton: Fraction
    G_heavy: Fraction
    self_coefficient: Fraction


def canonical_yukawa_leg_factors(
    dF: int,
    dS: int,
) -> CanonicalYukawaLegFactors:
    """Return canonical exact SU(2) leg factors for one T3 Yukawa invariant."""
    dF = int(dF)
    dS = int(dS)
    if dF < 1 or dS < 1:
        raise ValueError("SU(2) representation dimensions must be positive.")
    if abs(dS - dF) != 1:
        raise ValueError(
            f"T3 Yukawa requires dS=dF+/-1, got dF={dF}, dS={dS}."
        )
    d_larger = max(dF, dS)
    g_scalar = Fraction(d_larger, dS)
    g_lepton = Fraction(d_larger, 2)
    g_heavy = Fraction(d_larger, dF)
    return CanonicalYukawaLegFactors(
        dF=dF,
        dS=dS,
        d_larger=d_larger,
        G_scalar=g_scalar,
        G_lepton=g_lepton,
        G_heavy=g_heavy,
        self_coefficient=Fraction(1, 2) * (g_lepton + g_heavy),
    )
