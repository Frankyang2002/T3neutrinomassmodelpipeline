"""Isolated, non-certifying T3 leading-one-loop completeness tools."""
from validation.matching.fermion.hard_matching import evaluate_hard_scalar_channel, triangle_ratio, b0bar
__all__ = ['evaluate_hard_scalar_channel', 'triangle_ratio', 'b0bar', 'ALL_MODELS', 'build_ledger']

# Retain package-level imports without executing inventory ahead of its CLI.
def __getattr__(name):
    if name in ('ALL_MODELS', 'build_ledger'):
        from validation.matching.fermion import hard_matching as inventory
        return getattr(inventory, name)
    raise AttributeError(name)
