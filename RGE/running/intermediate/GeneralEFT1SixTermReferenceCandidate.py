"""One-loop self-mixing candidate in the Fonseca--Olgoso--Santiago convention.

JHEP 07 (2026) 094 Eq. (3.10), arXiv:2512.15866v1 Eq. (22): the six
channels without the additional crossed-Yukawa contraction. Independently
transcribed gauge and gaugeless terms are checked on A(-4) LLSS and LLHH.

The gauge form used here follows the Ward-covariant candidate with the
transposed fermion Casimir. The two published gauge forms are equivalent on
gauge-invariant tensors. Aebischer et al. JHEP 09 (2026) 159 Eq. (4.85)
retains the unstarred crossed term. Benchmark checks cover this self-mixing
block; threshold inputs and the complete matched EFT remain separate checks.
"""
from __future__ import annotations

import numpy as np

from .GeneralEFT1CrossedWardCandidate import candidate_beta
from .GeneralEFT1SevenTermFlow import Couplings, TERMS, total_beta

MODE = 'fonseca_eq22_six_term'


def six_term_beta(c: np.ndarray, couplings: Couplings) -> dict[str, np.ndarray]:
    """Reuse tested six non-crossed channels; crossed contribution exactly zero."""
    parts = candidate_beta(c, couplings)
    parts['crossed_yukawa'] = np.zeros_like(c, dtype=np.complex128)
    if set(parts) != set(TERMS):
        raise RuntimeError('Wilson beta-term inventory changed')
    return parts


def six_term_beta_total(c: np.ndarray, couplings: Couplings) -> np.ndarray:
    return total_beta(six_term_beta(c, couplings))
