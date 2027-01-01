"""Neutrino observables regression checks."""
from __future__ import annotations

# Neutrino mass convention

import unittest

import numpy as np
import sympy as sp
from Numerical.observables.Neutrinos import numerical_neutrino_mass_matrix as solver_mass

from Numerical.observables.LowEnergyNeutrino import (
    build_neutrino_mass_matrix,
    numerical_neutrino_mass_matrix,
)


class NeutrinoMassConventionTests(unittest.TestCase):
    """Keep symbolic and numerical C5 -> m_nu conventions identical."""

    def setUp(self) -> None:
        self.vev_gev = 246.22
        self.c5 = np.array(
            [
                [1.0e-14 + 2.0e-15j, 3.0e-15 - 1.0e-15j, -2.0e-15 + 4.0e-16j],
                [3.0e-15 - 1.0e-15j, 8.0e-15 + 0.0j, 5.0e-16 + 7.0e-16j],
                [-2.0e-15 + 4.0e-16j, 5.0e-16 + 7.0e-16j, 1.2e-14 - 3.0e-15j],
            ],
            dtype=complex,
        )

    def test_numeric_conversion_is_minus_v_squared_over_two_c5(self) -> None:
        expected = -0.5 * self.vev_gev**2 * self.c5
        result = numerical_neutrino_mass_matrix(
            self.c5,
            vev_gev=self.vev_gev,
        )
        np.testing.assert_allclose(result, expected, rtol=1.0e-14, atol=0.0)

    def test_symbolic_and_numeric_conversions_agree(self) -> None:
        c5_symbolic = sp.Matrix(self.c5.tolist())
        symbolic_mass = build_neutrino_mass_matrix(
            c5_symbolic,
            vev=sp.Float(self.vev_gev),
        )
        np.testing.assert_allclose(solver_mass(self.c5, vev_gev=self.vev_gev),
                                   -0.5 * self.vev_gev**2 * self.c5, rtol=1e-14, atol=0)
        symbolic_numeric = np.asarray(
            symbolic_mass.evalf().tolist(),
            dtype=complex,
        )
        numerical_mass = numerical_neutrino_mass_matrix(
            self.c5,
            vev_gev=self.vev_gev,
        )
        np.testing.assert_allclose(
            numerical_mass,
            symbolic_numeric,
            rtol=1.0e-13,
            atol=1.0e-30,
        )

    def test_numeric_conversion_preserves_symmetry(self) -> None:
        result = numerical_neutrino_mass_matrix(
            self.c5,
            vev_gev=self.vev_gev,
        )
        np.testing.assert_allclose(
            result,
            result.T,
            rtol=1.0e-14,
            atol=0.0,
        )


    def test_solver_preserves_symmetry(self):
        mass = solver_mass(self.c5, vev_gev=self.vev_gev)
        np.testing.assert_allclose(mass, mass.T, rtol=1e-14, atol=0)

# Takagi refactor

"""Majorana reconstruction, unitarity and charged-lepton basis checks."""
import unittest
import numpy as np
from Numerical.observables.Neutrinos import takagi_factorization, calculate_neutrino_observables
from Numerical.observables.Neutrinos import charged_lepton_mass_basis_matrix


class TakagiTests(unittest.TestCase):
    def check_matrix(self, m):
        u, masses, residual = takagi_factorization(m)
        np.testing.assert_allclose(u.conj().T @ u, np.eye(3), atol=2e-12, rtol=0)
        expected = np.linalg.svd(m, compute_uv=False)[::-1]
        np.testing.assert_allclose(masses, expected, atol=1e-24, rtol=1e-12)
        self.assertLess(residual, 1e-12)

    def test_rank_one(self):
        x = np.array([1, 2j, 3-1j])
        self.check_matrix(np.outer(x,x)*1e-12)

    def test_null_and_degenerate_spaces(self):
        rng = np.random.default_rng(10)
        for spectrum in ([0,0,0], [0,0,5], [0,1,5], [2,2,5], [3,3,3]):
            for _ in range(10):
                u, _ = np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
                self.check_matrix(u @ np.diag(spectrum) @ u.T * 1e-11)

    def test_charged_lepton_basis_and_ordering(self):
        rng = np.random.default_rng(51)
        def unitary():
            return np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
        left, right, nu = unitary(), unitary(), unitary()
        ye = left @ np.diag([3e-6, 6e-4, .01]) @ right.conj().T
        for order, spectrum in [('NO',[1,2,5]), ('IO',[5,5.1,1])]:
            m = nu.conj() @ np.diag(spectrum) @ nu.conj().T * 1e-11
            obs = calculate_neutrino_observables(charged_lepton_mass_basis_matrix(m,ye))
            self.assertEqual(obs.ordering, order)
            np.testing.assert_allclose(obs.masses_ev,np.array(spectrum)*.01,rtol=1e-12)
            np.testing.assert_allclose(obs.pmns_abs,abs(left.conj().T @ nu),atol=1e-12,rtol=0)

# Neutrino mass architecture

"""Architecture contracts for symbolic C5 -> m_nu ownership."""


from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RGE_STAGE = (
    PROJECT_ROOT
    / "RGE"
    / "running"
    / "weinberg"
    / "FullFlavorWeinbergStage.py"
)
MASS_PHYSICS = PROJECT_ROOT / "Numerical" / "observables" / "LowEnergyNeutrino.py"
LOW_ENERGY = PROJECT_ROOT / "Numerical" / "observables" / "LowEnergyNeutrino.py"


def _source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def test_full_flavor_rge_stage_contains_only_c5_rge_implementation() -> None:
    source = _source(RGE_STAGE)

    assert "def run_full_flavor_weinberg_stage(" in source
    assert "beta_weinberg_matrix" in source
    assert "Numerical.observables.NeutrinoMass" not in source
    assert "def build_neutrino_mass_matrix(" not in source
    assert "def run_symbolic_neutrino_mass_stage(" not in source
    assert "neutrino_mass_matrix.txt" not in source


def test_historical_full_flavor_stage_is_removed() -> None:
    historical = (
        PROJECT_ROOT
        / "RGE"
        / "running"
        / "weinberg"
        / "FlavorMatchedWeinbergStage.py"
    )
    assert not historical.exists()


def test_symbolic_neutrino_mass_physics_owns_c5_to_mass_conversion() -> None:
    source = _source(MASS_PHYSICS)

    assert "def build_neutrino_mass_matrix(" in source
    assert "def run_symbolic_neutrino_mass_stage(" in source
    assert "m_nu = -(v^2/2) C5" in source
    assert "neutrino_mass_matrix.txt" in source
    assert "NeutrinoMassStatus" in source
    assert "beta_weinberg_matrix" not in source


def test_low_energy_facade_uses_physics_neutrino_mass_stage() -> None:
    source = _source(LOW_ENERGY)

    assert "def run_symbolic_neutrino_mass_stage(" in source
    assert (
        "_run_symbolic_neutrino_mass_stage = run_symbolic_neutrino_mass_stage"
        in source
    )

# Low energy neutrino architecture

"""Architecture contracts for the post-matching neutrino calculation.

The central ``pipeline.py`` must show the physical order of the low-energy
calculation, while detailed C5/RGE/file bookkeeping belongs in
``Numerical/observables/LowEnergyNeutrino.py``.  These tests intentionally avoid numerical
physics changes; they protect the refactor boundary and existing output keys.
"""


import ast
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
PIPELINE_PATH = PROJECT_ROOT / "pipeline.py"
LOW_ENERGY_PATH = PROJECT_ROOT / "Numerical" / "observables" / "LowEnergyNeutrino.py"


def low_energy_neutrino_architecture_source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def _tree(path: Path) -> ast.Module:
    return ast.parse(low_energy_neutrino_architecture_source(path))


def _function(path: Path, name: str) -> ast.FunctionDef:
    matches = [
        node
        for node in _tree(path).body
        if isinstance(node, ast.FunctionDef) and node.name == name
    ]
    assert len(matches) == 1, f"expected exactly one {name}() in {path.name}"
    return matches[0]


def test_pipeline_imports_named_low_energy_physics_stages() -> None:
    imports = [
        node
        for node in _tree(PIPELINE_PATH).body
        if isinstance(node, ast.ImportFrom)
        and node.module == "Numerical.observables.LowEnergyNeutrino"
    ]

    assert len(imports) == 1
    assert {alias.name for alias in imports[0].names} == {
        "build_symbolic_neutrino_mass",
        "organise_matched_weinberg_coefficient",
        "run_full_flavor_weinberg_rge",
        "run_numerical_neutrino_observables",
        "run_smeft_weinberg_rge",
    }


def test_pipeline_no_longer_contains_low_energy_implementation_details() -> None:
    pipeline_source = low_energy_neutrino_architecture_source(PIPELINE_PATH)
    function_names = {
        node.name
        for node in _tree(PIPELINE_PATH).body
        if isinstance(node, ast.FunctionDef)
    }

    assert "organise_c5_input" not in function_names
    assert "matched_c5_path" not in function_names
    assert "run_matched_weinberg_rge_stage" not in function_names
    assert "run_symbolic_flavor_weinberg_stage" not in function_names
    assert "run_symbolic_neutrino_mass_stage" not in function_names
    assert "run_numerical_weinberg_stage" not in function_names

    assert "RGE.matching.MatchedWeinbergRGE" not in pipeline_source
    assert "RGE.running.weinberg.FlavorMatchedWeinbergStage" not in pipeline_source
    assert "RGE.running.weinberg.NumericalWeinbergStage" not in pipeline_source
    assert "RGE.phenomenology.NeutrinoObservables" not in pipeline_source


def test_pipeline_keeps_low_energy_physics_order_explicit() -> None:
    node = _function(PIPELINE_PATH, "_run_low_energy_neutrino_stages")
    source = ast.get_source_segment(low_energy_neutrino_architecture_source(PIPELINE_PATH), node)
    assert source is not None

    ordered_calls = (
        "run_smeft_weinberg_rge",
        "run_full_flavor_weinberg_rge",
        "build_symbolic_neutrino_mass",
        "run_numerical_neutrino_observables",
    )
    positions = [source.index(name) for name in ordered_calls]
    assert positions == sorted(positions)


def test_main_organises_c5_before_intermediate_and_low_energy_stages() -> None:
    node = _function(PIPELINE_PATH, "main")
    source = ast.get_source_segment(low_energy_neutrino_architecture_source(PIPELINE_PATH), node)
    assert source is not None

    organise = source.index("organise_matched_weinberg_coefficient")
    intermediate = source.index("_run_intermediate_eft_stages")
    low_energy = source.index("_run_low_energy_neutrino_stages")

    assert organise < intermediate < low_energy


def test_low_energy_module_retains_existing_machine_output_contract() -> None:
    constants = {
        node.value
        for node in ast.walk(_tree(LOW_ENERGY_PATH))
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }

    # These summary keys and payload keys are consumed by existing reports and
    # regression tooling.  Refactoring module boundaries must not rename them.
    required_tokens = {
        "WeinbergCoefficientFile",
        "RGEStatus",
        "C5BetaFile",
        "FlavorRGEStatus",
        "C5FlavorBetaMatrixFile",
        "NeutrinoMassStatus",
        "NeutrinoMassMatrixFile",
        "NumericalRGEStatus",
        "NeutrinoMassMatrixLowScaleFile",
        "NeutrinoObservableStatus",
        "NeutrinoObservablesFile",
    }

    assert required_tokens <= constants


def test_low_energy_module_keeps_existing_c5_data_directory_contract() -> None:
    source = low_energy_neutrino_architecture_source(LOW_ENERGY_PATH)
    node = _function(LOW_ENERGY_PATH, "organise_matched_weinberg_coefficient")
    function_source = ast.get_source_segment(source, node)
    assert function_source is not None

    assert 'record.output_dir / "data"' in function_source
    assert "Refusing to overwrite existing RGE input" in function_source
    assert 'summary["WeinbergCoefficientFile"]' in function_source
