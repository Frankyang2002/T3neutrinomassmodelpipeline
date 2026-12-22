"""Physical interpretation of a saved SM+Weinberg trajectory.

This module owns the map from a numerical running C5 trajectory to physical
neutrino quantities:

    C5(mu) -> m_nu(mu) -> charged-lepton mass basis -> observables.

It deliberately contains no ODE integration and depends only on the
trajectory protocol defined below; any object implementing the existing
``n_points``/``point_at_index`` interface can be consumed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

import numpy as np

from physics.NeutrinoMass import (
    numerical_neutrino_mass_matrix,
)
from physics.NeutrinoObservables import (
    NeutrinoObservables,
    calculate_neutrino_observables,
)


from Numerical.observables.Neutrinos import (_RunningPoint, _Trajectory, ScaleDependentNeutrinoPoint,
    neutrino_mass_from_c5, charged_lepton_mass_basis_matrix, scale_dependent_neutrino_observables)
