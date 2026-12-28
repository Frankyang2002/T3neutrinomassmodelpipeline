"""Generic native InputForm lexical checks and independent UV radial integral."""
from __future__ import annotations
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.integrate import quad

class DirectBridgeError(ValueError):
    """Input does not obey the explicitly verified source contraction."""

def _require(ok: bool, message: str) -> None:
    if not ok:
        raise DirectBridgeError(message)

def digest_file(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()

def split_matchete_sum(expression: str) -> list[str]:
    """Split only top-level + and - in Mathematica InputForm.

    Retains leading signs and never splits nested coupling, CG or NCM tensors.
    This is a bounded lexical splitter, *not* a general Mathematica evaluator.
    """
    s = expression.strip().lstrip('\ufeff')
    _require(bool(s), 'Empty Matchete expression')
    levels = {'(': 0, '[': 0, '{': 0}
    opens = '([{'
    closes = {')': '(', ']': '[', '}': '{'}
    quoted = escaped = False
    start = 0
    terms: list[str] = []
    for i, ch in enumerate(s):
        if quoted:
            if escaped:
                escaped = False
            elif ch == '\\':
                escaped = True
            elif ch == '"':
                quoted = False
            continue
        if ch == '"':
            quoted = True
            continue
        if ch in opens:
            levels[ch] += 1
        elif ch in closes:
            other = closes[ch]
            levels[other] -= 1
            _require(levels[other] >= 0, 'Unbalanced Matchete bracket')
        elif (ch in '+-' and i > 0 and s[i-1].isspace() and
              i+1 < len(s) and s[i+1].isspace() and
              all(depth == 0 for depth in levels.values())):
            term = s[start:i].strip()
            _require(bool(term), 'Empty Matchete summand')
            terms.append(term)
            start = i
    _require(not quoted and not any(levels.values()), 'Unbalanced input')
    last = s[start:].strip()
    _require(bool(last), 'Empty trailing Matchete summand')
    terms.append(last)
    return terms

def _direct_uv_integrals(a: float, b: float, heavy: float) -> tuple[float, float]:
    """Exact topology and its leading-power expansion from UV radial quadrature."""
    r1, r2 = a/heavy**2, b/heavy**2

    def integrate(leading_power: bool) -> float:
        def integrand(x: float) -> float:
            # The expanded integrand is x/[(x+r1)(x+r2)] - 1/(1+x).
            numerator = x*(1 - r1 - r2) - r1*r2 if leading_power else x
            return numerator/((x + r1)*(x + r2)*(1 + x))

        breaks = (0.0, min(r1, r2), max(r1, r2), 1.0, np.inf)
        pieces = [quad(integrand, lo, hi, epsabs=1e-11, epsrel=1e-11)
                  for lo, hi in zip(breaks, breaks[1:]) if lo < hi]
        _require(sum(error for _, error in pieces) < 1e-8, 'UV radial quadrature did not converge')
        return sum(integral for integral, _ in pieces)/heavy

    return integrate(False), integrate(True)
