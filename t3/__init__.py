"""Compatibility aliases for the former portable t3 package. Use Numerical instead."""
from importlib import import_module
import sys

for _old, _new in {'catalogue': 'common.T3Model', 'models': 'Numerical.matching.mass_basis.ScalarMassBasis', 'matching': 'Numerical.matching.ScalarMatching', 'pipeline': 'Numerical.Pipeline', 'uv': 'Numerical.running', 'eft1': 'Numerical.running.Wilson', 'fermion_start': 'Numerical.matching.FermionMatching', 'smeft': 'Numerical.running.SMEFT', 'observables': 'Numerical.observables.Neutrinos', 'fixtures': 'examples.NumericalDemo'}.items():
    _module = import_module(_new)
    sys.modules[__name__ + "." + _old] = _module
    globals()[_old] = _module

# Legacy convenience names; the maintained definitions live in the pipeline and examples.
fermion_start.prepare = pipeline.prepare
fermion_start.example = fixtures.example
uv.direct_triangle = fermion_start.direct_triangle
