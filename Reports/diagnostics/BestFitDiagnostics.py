"""
Physics diagnostics for a fitted T3 oscillation point.

This module reconstructs the best parameter point from an
OscillationOptimizer result and reruns the authoritative numerical pipeline
while retaining the final SM+Weinberg trajectory.

It produces:
- low-energy neutrino masses and their sum;
- the matched C5 matrix at the scalar threshold;
- the low-energy C5 and m_nu matrices;
- |PMNS|;
- scale-dependent neutrino masses;
- scale-dependent |C5_ij|;
- threshold mass diagnostics;
- standard thesis-ready plots.

No matching formula or oscillation observable definition is duplicated here.
The module reuses FinalC5TrajectoryAdapter, ScanCLI, T3Trajectory,
WeinbergTrajectory and Numerical.observables.Neutrinos.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any, Mapping

import matplotlib.pyplot as plt
import numpy as np


def _save_figure(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(path, dpi=180, bbox_inches="tight")
    plt.close()


def _plot_matrix_abs(
    matrix: np.ndarray,
    *,
    title: str,
    output_path: Path,
    scientific: bool = True,
) -> None:
    values = np.abs(np.asarray(matrix, dtype=complex))

    plt.figure(figsize=(5.4, 4.8))
    image = plt.imshow(values)
    plt.colorbar(image, label="Absolute value")
    plt.xticks(range(3), ["1", "2", "3"])
    plt.yticks(range(3), ["1", "2", "3"])
    plt.xlabel("Column")
    plt.ylabel("Row")
    plt.title(title)

    for i in range(3):
        for j in range(3):
            text = (
                f"{values[i, j]:.2e}"
                if scientific
                else f"{values[i, j]:.4g}"
            )
            plt.text(
                j,
                i,
                text,
                ha="center",
                va="center",
            )

    _save_figure(output_path)


def _plot_pmns_abs(
    pmns_abs: np.ndarray,
    output_path: Path,
) -> None:
    values = np.asarray(pmns_abs, dtype=float)

    plt.figure(figsize=(5.4, 4.8))
    image = plt.imshow(values, vmin=0.0, vmax=1.0)
    plt.colorbar(image, label=r"$|U_{\rm PMNS}|$")
    plt.xticks(range(3), ["1", "2", "3"])
    plt.yticks(range(3), [r"$e$", r"$\mu$", r"$\tau$"])
    plt.xlabel("Mass eigenstate")
    plt.ylabel("Charged-lepton flavour")
    plt.title(r"$|U_{\rm PMNS}|$")

    for i in range(3):
        for j in range(3):
            plt.text(
                j,
                i,
                f"{values[i, j]:.4f}",
                ha="center",
                va="center",
            )

    _save_figure(output_path)


def _plot_low_energy_masses(
    masses_ev: np.ndarray,
    output_path: Path,
) -> None:
    masses = np.asarray(masses_ev, dtype=float)

    plt.figure(figsize=(6.2, 4.6))
    x = np.arange(3)
    plt.bar(x, masses)
    plt.xticks(x, [r"$m_1$", r"$m_2$", r"$m_3$"])
    plt.ylabel("Mass [eV]")
    plt.title("Low-energy neutrino masses")
    plt.grid(True, axis="y", alpha=0.25)
    _save_figure(output_path)


def _plot_mass_running(
    scales_gev: np.ndarray,
    masses_ev: np.ndarray,
    output_path: Path,
) -> None:
    scales = np.asarray(scales_gev, dtype=float)
    masses = np.asarray(masses_ev, dtype=float)

    plt.figure(figsize=(7.2, 4.8))
    for index, label in enumerate(
        [r"$m_1$", r"$m_2$", r"$m_3$"]
    ):
        plt.plot(
            scales,
            masses[:, index],
            label=label,
            linewidth=1.4,
        )

    plt.xscale("log")
    plt.xlabel(r"Renormalisation scale $\mu$ [GeV]")
    plt.ylabel("Neutrino mass [eV]")
    plt.title("Neutrino-mass running in the final SM+Weinberg EFT")
    plt.grid(True, alpha=0.25)
    plt.legend()
    _save_figure(output_path)


def _plot_c5_running(
    scales_gev: np.ndarray,
    c5_matrices: np.ndarray,
    output_path: Path,
) -> None:
    scales = np.asarray(scales_gev, dtype=float)
    c5 = np.asarray(c5_matrices, dtype=complex)

    plt.figure(figsize=(7.6, 5.2))

    for i in range(3):
        for j in range(i, 3):
            values = np.abs(c5[:, i, j])
            positive = values > 0.0

            if not np.any(positive):
                continue

            plt.plot(
                scales[positive],
                values[positive],
                label=rf"$|C_5^{{{i+1}{j+1}}}|$",
                linewidth=1.0,
            )

    plt.xscale("log")
    plt.yscale("log")
    plt.xlabel(r"Renormalisation scale $\mu$ [GeV]")
    plt.ylabel(r"$|C_5^{ij}|$ [GeV$^{-1}$]")
    plt.title(r"Running Weinberg coefficient $C_5$")
    plt.grid(True, alpha=0.25)
    plt.legend(fontsize=8, ncol=2)
    _save_figure(output_path)


def run_best_fit_diagnostics(
    *,
    scan_config_path: Path,
    optimizer_result_path: Path,
    output_dir: Path,
    n_scale_points: int = 120,
    report_dir: Path | None = None,
) -> Path:
    """Recompute and characterize the best fitted T3 point."""

    from Numerical.diagnostics.TrajectoryDiagnostics import write_best_fit_diagnostics

    json_path = write_best_fit_diagnostics(
        scan_config_path=scan_config_path, optimizer_result_path=optimizer_result_path,
        output_dir=output_dir, n_scale_points=n_scale_points,
    )
    if report_dir is None:
        root = Path(__file__).resolve().parents[2]
        try:
            relative = Path(output_dir).resolve().relative_to(root / "output")
        except ValueError:
            report_dir = output_dir  # Preserve explicit custom output directories.
        else:
            report_dir = root / "Reports" / "output" / relative
    return render_best_fit_diagnostics(json_path, report_dir)


def render_best_fit_diagnostics(json_path: Path, output_dir: Path) -> Path:
    """Render plots and a summary from a saved best-fit JSON; no RGEs rerun."""
    payload = json.loads(Path(json_path).read_text(encoding="utf-8"))
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    low = payload["low_energy"]
    running = payload["running"]
    scales = payload["scales_gev"]
    thresholds = payload["threshold_diagnostics"]
    stored_chi2 = payload["stored_best_chi2"]
    order = payload["ordering"]
    mu_f, mu_s, mu_low = (scales[k] for k in (
        "mu_fermion_threshold", "mu_scalar_threshold", "mu_low"))
    masses_ev = np.asarray(low["masses_ev"])
    running_scales = np.asarray(running["mu_gev"])
    mass_running = np.asarray(running["masses_ev"])
    c5_running = np.asarray(running["c5_abs"])
    mnu_low_flavor = np.asarray(low["mnu_charged_lepton_basis_gev"]["real"]) + 1j * np.asarray(low["mnu_charged_lepton_basis_gev"]["imag"])
    low_c5 = np.asarray(low["c5"]["real"]) + 1j * np.asarray(low["c5"]["imag"])
    pmns_abs = np.asarray(low["pmns_abs"])

    _plot_low_energy_masses(
        masses_ev,
        output_dir / "neutrino_masses.png",
    )
    _plot_mass_running(
        running_scales,
        mass_running,
        output_dir / "neutrino_mass_running.png",
    )
    _plot_c5_running(
        running_scales,
        c5_running,
        output_dir / "c5_running.png",
    )
    _plot_matrix_abs(
        mnu_low_flavor * 1.0e9,
        title=r"$|m_\nu|$ in charged-lepton basis [eV]",
        output_path=output_dir / "mnu_matrix_abs.png",
    )
    _plot_matrix_abs(
        low_c5,
        title=r"Low-energy $|C_5|$ [GeV$^{-1}$]",
        output_path=output_dir / "c5_matrix_abs.png",
    )
    _plot_pmns_abs(
        pmns_abs,
        output_dir / "pmns_abs.png",
    )

    summary_lines = [
        "T3 best-fit physics diagnostics",
        "",
        f"stored_best_chi2: {stored_chi2:.12g}",
        f"ordering: {order}",
        f"mu_F [GeV]: {mu_f:.12g}",
        f"mu_S [GeV]: {mu_s:.12g}",
        f"mu_low [GeV]: {mu_low:.12g}",
        "",
        "Low-energy neutrino masses [eV]:",
        f"  m1 = {masses_ev[0]:.12g}",
        f"  m2 = {masses_ev[1]:.12g}",
        f"  m3 = {masses_ev[2]:.12g}",
        f"  sum = {np.sum(masses_ev):.12g}",
        "",
        "Mass splittings [eV^2]:",
        f"  Delta m21^2 = {low['delta_m21_sq_ev2']:.12g}",
        f"  Delta m31^2 = {low['delta_m31_sq_ev2']:.12g}",
        f"  Delta m32^2 = {low['delta_m32_sq_ev2']:.12g}",
        "",
        f"Takagi residual = {low['takagi_residual']:.12g}",
        "",
        "Heavy-fermion singular masses at mu_F [GeV]:",
    ]
    summary_lines.extend(
        f"  {value:.12g}"
        for value in thresholds["fermion_singular_masses_gev"]
    )
    summary_lines.append("")
    summary_lines.append(
        "Running scalar masses at mu_S [GeV]:"
    )
    summary_lines.extend(
        f"  {value:.12g}"
        for value in thresholds["scalar_running_masses_gev"]
    )

    (output_dir / "summary.txt").write_text(
        "\n".join(summary_lines) + "\n",
        encoding="utf-8",
    )

    print(f"Diagnostics written to: {output_dir}")
    print(
        "Low-energy masses [eV]: "
        + ", ".join(f"{x:.8g}" for x in masses_ev)
    )
    print(f"Sum m_nu [eV]: {np.sum(masses_ev):.8g}")

    return output_dir


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Recompute and characterize the best fitted T3 oscillation point."
        )
    )
    parser.add_argument(
        "scan_config",
        type=Path,
        help=(
            "Scan config defining the representation, base state, bindings, "
            "matching files and scales."
        ),
    )
    parser.add_argument(
        "--optimizer-result",
        type=Path,
        required=True,
        help="Successful OscillationOptimizer result JSON.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for raw best-fit physics JSON.",
    )
    parser.add_argument("--report-dir", type=Path, help="Presentation output directory; defaults to the mirrored Reports/output path for runs under output/.")
    parser.add_argument(
        "--n-scale-points",
        type=int,
        default=120,
        help=(
            "Number of logarithmically spaced final-EFT trajectory points. "
            "Default: 120."
        ),
    )
    return parser


def main() -> int:
    args = _build_parser().parse_args()

    run_best_fit_diagnostics(
        scan_config_path=args.scan_config,
        optimizer_result_path=args.optimizer_result,
        output_dir=args.output_dir,
        n_scale_points=args.n_scale_points,
        report_dir=args.report_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
