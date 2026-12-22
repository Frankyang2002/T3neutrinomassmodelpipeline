from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


GEV_TO_EV = 1.0e9


from Numerical.observables.Neutrinos import (NeutrinoObservables, takagi_factorization,
    _label_mass_eigenstates, calculate_neutrino_observables)


def _complex_matrix_from_file(path: Path) -> np.ndarray:
    payload = json.loads(
        Path(path).read_text(encoding="utf-8")
    )

    real = np.asarray(payload["real"], dtype=float)
    imag = np.asarray(payload["imag"], dtype=float)

    return real + 1j * imag


def run_neutrino_observables_stage(
    mass_matrix_path: Path,
    output_dir: Path,
    ordering: str = "AUTO",
) -> dict:
    """Read the low-scale mass matrix and save neutrino observables."""

    mass_matrix = _complex_matrix_from_file(
        mass_matrix_path
    )

    observables = calculate_neutrino_observables(
        mass_matrix,
        ordering=ordering,
    )

    if observables.takagi_residual > 1.0e-7:
        raise RuntimeError(
            "Takagi decomposition residual is too large: "
            f"{observables.takagi_residual}"
        )

    output_dir = Path(output_dir)
    data_dir = output_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    output_path = data_dir / "neutrino_observables.json"

    payload = {
        "NeutrinoObservableStatus": "Success",
        "Ordering": observables.ordering,
        "MassesEV": observables.masses_ev.tolist(),
        "DeltaM21SqEV2": observables.delta_m21_sq_ev2,
        "DeltaM31SqEV2": observables.delta_m31_sq_ev2,
        "DeltaM32SqEV2": observables.delta_m32_sq_ev2,
        "PMNSAbs": observables.pmns_abs.tolist(),
        "TakagiResidual": observables.takagi_residual,
    }

    output_path.write_text(
        json.dumps(payload, indent=2),
        encoding="utf-8",
    )

    return {
        "NeutrinoObservableStatus": "Success",
        "NeutrinoObservablesFile": output_path.relative_to(output_dir).as_posix(),
        **payload,
    }
