"""Architecture contracts for final SM+Weinberg numerical naming."""

from __future__ import annotations

from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RUNNING = PROJECT_ROOT / "Numerical" / "running"
EVOLUTION = PROJECT_ROOT / "Numerical" / "running" / "SMEFT.py"
STAGE = PROJECT_ROOT / "Numerical" / "sources" / "CoefficientEvaluation.py"
TRAJECTORY = EVOLUTION
LOW_ENERGY = PROJECT_ROOT / "Numerical" / "observables" / "LowEnergyNeutrino.py"


def _source(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def test_canonical_evolution_names_describe_final_sm_weinberg_eft() -> None:
    source = _source(EVOLUTION)

    assert "class SMWeinbergInitialConditions:" in source
    assert "class SMWeinbergEvolutionResult:" in source
    assert "def evolve_sm_weinberg(" in source
    assert "solve_ivp" in source


def test_historical_numerical_weinberg_modules_are_removed() -> None:
    assert not (PROJECT_ROOT / "Numerical" / "WeinbergRunning.py").exists()
    assert not (PROJECT_ROOT / "Numerical" / "WeinbergStage.py").exists()


def test_canonical_stage_uses_canonical_evolution_names() -> None:
    source = _source(STAGE)

    assert "from Numerical.running.SMEFT import" in source
    assert "def run_sm_weinberg_numerical_stage(" in source
    assert "SMWeinbergInitialConditions(" in source
    assert "evolve_sm_weinberg(" in source
    assert "Numerical.WeinbergRunning" not in source


def test_trajectory_and_low_energy_facade_use_canonical_modules() -> None:
    trajectory = _source(TRAJECTORY)
    low_energy = _source(LOW_ENERGY)

    assert "def run_weinberg_trajectory(" in trajectory
    assert "Numerical.WeinbergRunning" not in trajectory

    assert "from Numerical.sources.CoefficientEvaluation import" in low_energy
    assert "_run_sm_weinberg_numerical_stage(" in low_energy
    assert "Numerical.WeinbergStage" not in low_energy
