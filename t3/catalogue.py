"""Ordinary T3 field assignments with at least one neutral component."""
FormalT3Dimensions = tuple[int, int, int] # For separate scalar fields


T3_CLASSES: dict[str, FormalT3Dimensions] = {
    "A": (1, 3, 2),
    "B": (2, 2, 1),
    "C": (2, 2, 3),
    "D": (3, 1, 2),
    "E": (3, 3, 2),
}

def _positive_su2_dimension(dimension: int) -> bool:
    """Return whether a dimension can label a finite SU(2) irrep."""
    return dimension >= 1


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
