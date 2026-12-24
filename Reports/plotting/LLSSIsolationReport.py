"""CSV, figures and donor reports for the conditional LLSS source-isolation study. No RG evolution or matching."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import numpy as np

CASES = ("W_FROZEN", "LLSS_OFF", "W_FULL")

SELECTED_SIX = ("A_+0", "B_+1", "C_+1", "D_-2", "E_+0", "E_-4")

OBSERVABLES = ("dm21_sq_eV2", "dm31_sq_eV2", "sin2_theta12", "sin2_theta13", "sin2_theta23")

HEATMAP_COLUMNS = tuple(
    (observable, comparison)
    for observable in OBSERVABLES
    for comparison in ("pct_vs_W_FROZEN", "pct_LLSS_OFF_vs_W_FROZEN")
)

OBS_LABEL = {
    "dm21_sq_eV2": r"Δm²21",
    "dm31_sq_eV2": r"Δm²3ℓ",
    "sin2_theta12": r"sin²θ12",
    "sin2_theta13": r"sin²θ13",
    "sin2_theta23": r"sin²θ23",
}

COMP_LABEL = {
    "pct_vs_W_FROZEN": "Running",
    "pct_LLSS_OFF_vs_W_FROZEN": "Mixing off",
}


def _percentage(full, frozen):
    return 100.0 * (full - frozen) / frozen if frozen is not None and frozen != 0 else None


def _write_csv(path, rows):
    fields = ["reference", "model", "status", "error"]
    fields.extend(k for row in rows for k in row if k not in fields)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _write_matrix_csv(path: Path, matrix: np.ndarray, rows: list[str], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["model", *cols])
        for model, values in zip(rows, matrix, strict=True):
            writer.writerow([model, *[("" if not np.isfinite(v) else repr(float(v))) for v in values]])


def _plot_style(args) -> dict:
    style = {
        "axis_label_fontsize": float(args.axis_label_fontsize),
        "bottom_tick_fontsize": float(args.bottom_tick_fontsize),
        "top_tick_fontsize": float(args.top_tick_fontsize),
        "y_tick_fontsize": float(args.y_tick_fontsize),
        "cell_fontsize": float(args.cell_fontsize),
        "colorbar_fontsize": float(args.colorbar_fontsize),
        "figure_width": float(args.figure_width),
        "row_height": float(args.row_height),
        "dpi": int(args.dpi),
    }
    for name, value in style.items():
        if name == "dpi":
            if not 72 <= value <= 1200:
                raise ValueError("--dpi must be 72..1200")
        elif not (math.isfinite(value) and value > 0):
            raise ValueError(f"Invalid positive plot style option {name}={value}")
    return style


def _build_heatmap_matrix(rows: list[dict], model_order: tuple[str, ...]) -> tuple[np.ndarray, list[str], list[str]]:
    lookup = {row["model"]: row for row in rows if row.get("status") == "VALID_EXPLORATORY"}
    valid_models = list(model_order)  # Preserve all 16 rows; blocked entries stay blank.
    col_labels = [COMP_LABEL[comp] for _, comp in HEATMAP_COLUMNS]
    matrix = np.full((len(valid_models), len(HEATMAP_COLUMNS)), np.nan, float)
    for i, model in enumerate(valid_models):
        row = lookup.get(model, {})
        for j, (obs, comp) in enumerate(HEATMAP_COLUMNS):
            key = f"{obs}_{comp}"
            value = row.get(key)
            try:
                v = float(value)
            except (TypeError, ValueError):
                continue
            if math.isfinite(v):
                matrix[i, j] = v
    return matrix, valid_models, col_labels


def _signed_log_heatmap(matrix: np.ndarray, row_labels: list[str], column_labels: list[str],
                        group_labels: list[str], output_path: Path, group_size: int, *,
                        linthresh: float = 1.0, style: dict | None = None):
    """Title-free thesis heatmap: observable headings on top, case labels below."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import SymLogNorm
    from matplotlib.ticker import FixedLocator, FuncFormatter

    style = dict(style or {})
    axis_fontsize = style.get("axis_label_fontsize", 13)
    bottom_fontsize = style.get("bottom_tick_fontsize", 10)
    top_fontsize = style.get("top_tick_fontsize", 13)
    y_fontsize = style.get("y_tick_fontsize", 11)
    cell_fontsize = style.get("cell_fontsize", 8)
    cb_fontsize = style.get("colorbar_fontsize", 10)
    width = style.get("figure_width", 15.0)
    height = max(5.5, style.get("row_height", 0.49) * len(row_labels) + 2.0)
    dpi = style.get("dpi", 300)

    a = np.asarray(matrix, float)
    valid = np.isfinite(a)
    if not valid.any():
        raise ValueError(f"No finite heatmap cells for {output_path}")
    if a.shape[1] != len(column_labels) or a.shape[0] != len(row_labels):
        raise ValueError("Heatmap axis length does not match matrix")
    if a.shape[1] != group_size * len(group_labels):
        raise ValueError("Heatmap observable heading count differs from paired columns")
    vmax = max(float(np.max(np.abs(a[valid]))), linthresh)
    norm = SymLogNorm(linthresh=linthresh, linscale=1.0,
                      vmin=-vmax, vmax=vmax, base=10)

    # Respect Matplotlib's default text and math fonts; only set export and
    # axis-formatting options required for consistent thesis figures.
    with plt.rc_context({"axes.formatter.use_mathtext": True,
                         "axes.unicode_minus": False,
                         "pdf.fonttype": 42, "ps.fonttype": 42,
                         "svg.fonttype": "none"}):
        cmap = plt.get_cmap("RdBu_r").copy()
        cmap.set_bad("white")
        fig = plt.figure(figsize=(width, height))
        # A reserved colourbar column prevents the colourbar/twin x-axis from
        # overlaying the rightmost "Mixing off" data column.
        gs = fig.add_gridspec(1, 2, width_ratios=(33, 1),
                              left=0.075, right=0.945,
                              bottom=0.090, top=0.925, wspace=0.055)
        ax = fig.add_subplot(gs[0, 0])
        cax = fig.add_subplot(gs[0, 1])
        image = ax.imshow(np.ma.masked_invalid(a), cmap=cmap, norm=norm, aspect="auto")
        # No figure title and no bottom x-axis title; the caption owns the explanation.
        ax.set_xticks(np.arange(a.shape[1]))
        ax.set_xticklabels(column_labels, fontsize=bottom_fontsize)
        ax.set_yticks(np.arange(a.shape[0]))
        ax.set_yticklabels(row_labels, fontsize=y_fontsize)
        ax.set_ylabel("T3 model", fontsize=axis_fontsize)
        ax.tick_params(axis="x", length=0, pad=9)
        ax.tick_params(axis="y", length=0, pad=7)

        centres = [i*group_size + 0.5*(group_size-1) for i in range(len(group_labels))]
        upper = ax.twiny()
        upper.set_xlim(ax.get_xlim())
        upper.set_xticks(centres)
        upper.set_xticklabels(group_labels, fontsize=top_fontsize)
        upper.tick_params(axis="x", length=0, pad=10)
        upper.spines["top"].set_visible(False)

        for i in range(a.shape[0]):
            for j in range(a.shape[1]):
                value = a[i, j]
                if not np.isfinite(value):
                    continue
                magnitude = abs(value)
                if magnitude >= 1e4:
                    label = f"{value:+.1e}"
                elif magnitude >= 10:
                    label = f"{value:+.1f}"
                elif magnitude >= 1:
                    label = f"{value:+.2f}"
                elif magnitude >= 0.1:
                    label = f"{value:+.3f}"
                elif magnitude >= 0.01:
                    label = f"{value:+.4f}"
                else:
                    label = f"{value:+.2e}"
                r, g, b, _ = cmap(norm(value))
                luminance = 0.2126*r + 0.7152*g + 0.0722*b
                ax.text(j, i, label, ha="center", va="center", fontsize=cell_fontsize,
                        color="white" if luminance < 0.48 else "black")
        ax.set_xticks(np.arange(-0.5, a.shape[1], 1), minor=True)
        ax.set_yticks(np.arange(-0.5, a.shape[0], 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.7)
        ax.tick_params(which="minor", bottom=False, left=False)
        for x in range(group_size, a.shape[1], group_size):
            ax.axvline(x-0.5, color="black", linewidth=1.3)
        top = int(math.floor(math.log10(vmax))) if vmax >= 10 else 0
        decades = [10.0**i for i in range(top+1)]
        ticks = sorted(set([-d for d in decades] + [0.0] + decades))
        ticks = [v for v in ticks if abs(v) <= vmax]
        cbar = fig.colorbar(image, cax=cax)
        cbar.locator = FixedLocator(ticks)
        cbar.formatter = FuncFormatter(
            lambda v, pos: "0" if v == 0 else (f"{v:.0e}" if abs(v) >= 1e4 else f"{v:g}"))
        cbar.update_ticks()
        cbar.set_label("Signed change (%)", fontsize=cb_fontsize)
        cbar.ax.tick_params(labelsize=cb_fontsize)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
        fig.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
        plt.close(fig)


def _render_heatmaps(out: Path, rows: list[dict], model_order: tuple[str, ...],
                     stem: str, style: dict | None = None) -> None:
    matrix, models, col_labels = _build_heatmap_matrix(rows, model_order)
    if not models or not np.isfinite(matrix).any():
        return
    short_rows = [model.replace("_", "(") + ")" for model in models]
    plots, tables = out / "plots", out / "csv"
    observable_headers = [
        r"$\Delta m^2_{21}$", r"$\Delta m^2_{3\ell}$",
        r"$\sin^2\theta_{12}$", r"$\sin^2\theta_{13}$", r"$\sin^2\theta_{23}$",
    ]
    _write_matrix_csv(tables / f"{stem}_heatmap_table.csv", matrix, models, col_labels)
    _signed_log_heatmap(
        matrix, short_rows, col_labels, observable_headers,
        plots / f"{stem}_heatmap_percent.png", 2, style=style)

    # Split plots remain available for readability in thesis pages.
    for name, ix, headings in (
        ("masssq", [0, 1, 2, 3], observable_headers[:2]),
        ("mixing", [4, 5, 6, 7, 8, 9], observable_headers[2:]),
    ):
        subset = matrix[:, ix]
        labels = [col_labels[i] for i in ix]
        _write_matrix_csv(tables / f"{stem}_{name}_heatmap_table.csv", subset, models, labels)
        _signed_log_heatmap(subset, short_rows, labels, headings,
                            plots / f"{stem}_{name}_heatmap_percent.png", 2, style=style)


def _write_long_heatmap_csv(path: Path, rows: list[dict], model_order: tuple[str, ...]) -> None:
    valid = {row["model"]: row for row in rows if row.get("status") == "VALID_EXPLORATORY"}
    fieldnames = ("model", "observable", "comparison", "relative_change_percent")
    output_rows = []
    for model in model_order:
        row = valid.get(model)
        if row is None:
            continue
        for observable, comparison in HEATMAP_COLUMNS:
            key = f"{observable}_{comparison}"
            value = row.get(key)
            output_rows.append({
                "model": model,
                "observable": observable,
                "comparison": comparison,
                "relative_change_percent": "" if value is None else repr(float(value)),
            })
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output_rows)


def _rederive_heatmap_percentages(rows: list[dict]) -> list[dict]:
    """Regenerate both plotted comparisons from the THREE raw observables.

    Supports the earlier CSV with full-vs-off percentages and ensures replot
    does not depend on those obsolete fields. A missing/zero frozen denominator
    produces a blank cell rather than an artificial zero.
    """
    result = []
    for original in rows:
        row = dict(original)
        if row.get("status") != "VALID_EXPLORATORY":
            result.append(row)
            continue
        for obs in OBSERVABLES:
            values = []
            for case in CASES:
                raw = row.get(f"{obs}_{case}")
                try:
                    value = float(raw)
                except (TypeError, ValueError):
                    value = float("nan")
                values.append(value)
            frozen, off, full = values
            if not all(math.isfinite(x) for x in values) or frozen == 0:
                row[f"{obs}_pct_vs_W_FROZEN"] = None
                row[f"{obs}_pct_LLSS_OFF_vs_W_FROZEN"] = None
                row[f"{obs}_pct_LLSS_effect_vs_W_FROZEN"] = None
            else:
                row[f"{obs}_pct_vs_W_FROZEN"] = _percentage(full, frozen)
                row[f"{obs}_pct_LLSS_OFF_vs_W_FROZEN"] = _percentage(off, frozen)
                row[f"{obs}_pct_LLSS_effect_vs_W_FROZEN"] = 100.0 * (full - off) / frozen
        result.append(row)
    return result


def _fmt_pct(value) -> str:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return "--"
    if not math.isfinite(v):
        return "--"
    return f"{v:+.3e}" if abs(v) >= 10000 or (0 < abs(v) < 0.001) else f"{v:+.3f}"


def _write_donor_report(out: Path, rows: list[dict], inventory: tuple[str, ...],
                        reference: str, style: dict) -> None:
    """Generate a numerical report from existing three-way observables only."""
    tag = reference.replace("-", "m").replace("+", "p")
    display_ref = reference.replace("_", "(") + ")"
    report_dir = out / "reports"
    report_dir.mkdir(parents=True, exist_ok=True)
    indexed = {row.get("model"): row for row in rows}
    valid = [m for m in inventory if indexed.get(m, {}).get("status") == "VALID_EXPLORATORY"]
    blocked = [m for m in inventory if m not in valid]
    headings = {
        "dm21_sq_eV2": r"$\Delta m^2_{21}$",
        "dm31_sq_eV2": r"$\Delta m^2_{3\ell}$",
        "sin2_theta12": r"$\sin^2\theta_{12}$",
        "sin2_theta13": r"$\sin^2\theta_{13}$",
        "sin2_theta23": r"$\sin^2\theta_{23}$",
    }
    lines = [
        f"# EFT1 LLSS mixing isolation: {display_ref} donor", "",
        f"Completed exploratory models: **{len(valid)}/{len(inventory)}**.", "",
        "## Method and percentage definitions", "",
        "All three cases use the same UV-to-fermion matching, renormalisable EFT1",
        "background, simultaneous scalar-threshold matching, and SMEFT evolution.",
        "Only the dimension-five Wilson evolution is changed: frozen (all Wilson beta",
        "functions zero), mixing off (only the quartic LLSS-to-LLHH source removed),",
        "or running (complete candidate Wilson beta).", "",
        r"$\delta_{\rm Running}=100(O_{\rm Running}-O_{\rm Frozen})/O_{\rm Frozen}$.", "",
        r"$\delta_{\rm MixingOff}=100(O_{\rm MixingOff}-O_{\rm Frozen})/O_{\rm Frozen}$.", "",
        "Both are signed percentages with a **common frozen denominator**.",
        "The difference between these columns isolates the observable response to",
        "restoring the LLSS-to-Weinberg quartic mixing term.", "",
        "## Numerical comparison", "",
    ]
    report_data = {"reference": reference, "completed": len(valid), "requested": len(inventory),
                   "blocked": blocked, "observables": {}}
    tex = [
        r"% Generated numerical report; exploratory results only.",
        rf"\subsection*{{EFT1 LLSS mixing isolation: {display_ref} donor}}",
        r"All percentage differences use the same frozen-Wilson denominator:",
        r"\[\delta_{\mathrm{Running}}=100\frac{O_{\mathrm{Running}}-O_{\mathrm{Frozen}}}{O_{\mathrm{Frozen}}},\qquad"
        r"\delta_{\mathrm{MixingOff}}=100\frac{O_{\mathrm{MixingOff}}-O_{\mathrm{Frozen}}}{O_{\mathrm{Frozen}}}.\]",
    ]
    for group_title, obs_group in (
        ("Mass-squared differences", OBSERVABLES[:2]),
        ("Mixing-angle observables", OBSERVABLES[2:]),
    ):
        cols = ["Model"]
        for obs in obs_group:
            cols += [f"{headings[obs]} Running", f"{headings[obs]} Mixing off"]
        lines.extend([f"### {group_title}", "", "| " + " | ".join(cols) + " |",
                      "| " + " | ".join(["---"] + ["---:"] * (len(cols)-1)) + " |"])
        tex.extend([rf"\paragraph{{{group_title}}}", r"\begin{center}",
                    r"\begin{tabular}{l" + "r" * (len(cols)-1) + "}", r"\hline",
                    "Model & " + " & ".join(
                        [rf"{headings[o]} R" if kind == "R" else rf"{headings[o]} M-off"
                         for o in obs_group for kind in ("R", "M")]) + r" \\", r"\hline"])
        for model in inventory:
            row = indexed.get(model, {})
            obs_vals = []
            for obs in obs_group:
                obs_vals.extend([
                    _fmt_pct(row.get(f"{obs}_pct_vs_W_FROZEN")),
                    _fmt_pct(row.get(f"{obs}_pct_LLSS_OFF_vs_W_FROZEN")),
                ])
            label = model.replace("_", "(") + ")"
            lines.append("| " + " | ".join([label, *obs_vals]) + " |")
            tex.append(label + " & " + " & ".join(obs_vals) + r" \\")
        lines.append("")
        tex.extend([r"\hline", r"\end{tabular}", r"\end{center}"])
    lines.extend(["## Observable-level diagnostics", "",
                  "| Observable | Median abs(Running) (%) | Median abs(Mixing off) (%) |",
                  "| --- | ---: | ---: |"])
    for obs in OBSERVABLES:
        a, b = [], []
        for m in valid:
            row = indexed[m]
            try:
                full = float(row.get(f"{obs}_pct_vs_W_FROZEN"))
                off = float(row.get(f"{obs}_pct_LLSS_OFF_vs_W_FROZEN"))
            except (TypeError, ValueError):
                continue
            if math.isfinite(full) and math.isfinite(off):
                a.append(abs(full))
                b.append(abs(off))
        med_a = float(np.median(a)) if a else None
        med_b = float(np.median(b)) if b else None
        report_data["observables"][obs] = {
            "n_finite": len(a), "median_abs_running_percent": med_a,
            "median_abs_mixing_off_percent": med_b,
        }
        lines.append(f"| {headings[obs]} | {_fmt_pct(med_a)} | {_fmt_pct(med_b)} |")
    lines.extend(["", "## Figures", "",
                  "- `plots/all16_heatmap_percent.png` (and `.pdf`): 16 x 10 comparison.",
                  "- `plots/all16_masssq_heatmap_percent.png` (and `.pdf`).",
                  "- `plots/all16_mixing_heatmap_percent.png` (and `.pdf`).", "",
                  "## Scope and limitations", "",
                  "These are conditional exploratory numerical results. The chosen candidate",
                  "Wilson anomalous dimension, source-to-Weyl normalisation, scalar basis",
                  "maps and independent hard one-loop matching are not fully certified.",
                  "The `Frozen` case freezes the Wilson RGEs only: the renormalisable",
                  "EFT1 scalar evolution is active in every comparison. The resulting",
                  "plots are not numerically interchangeable with the original EFT1-off",
                  "figure that also freezes the scalar background.", "",
                  "Large mass-squared changes can coexist with very small mixing-angle",
                  "changes when the flavour matrix is approximately rescaled.", "",
                  "A conclusion that LLSS dominates is justified only when the Running",
                  "column is much larger than the Mixing-off column for the relevant",
                  "observables; exceptions must be reported rather than discarded.", "",
                  f"Blocked or missing models: {', '.join(blocked) if blocked else 'none'}.", ""])
    tex.extend([r"\noindent\emph{Exploratory, uncertified Wilson/matching normalisation.} ",
                r"All three conditions retain renormalisable EFT1 running; only the Wilson source is isolated."])
    (report_dir / f"eft1_llss_{tag}_report.md").write_text("\n".join(lines), encoding="utf-8")
    (report_dir / f"eft1_llss_{tag}_report.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")
    report_data["plot_style"] = style
    (report_dir / f"eft1_llss_{tag}_summary.json").write_text(
        json.dumps(report_data, indent=2, allow_nan=False) + "\n", encoding="utf-8")

