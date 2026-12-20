"""Write the browser review and Appendix B tables for the general T3 refits."""

import argparse
import csv
from html import escape
from math import asin, degrees, sqrt
from pathlib import Path

from Numerical.core.State import T3Representation
from scripts import RunT3ThesisGeneralRebuild as run
from scripts import RunT3ThesisSequentialRebuild as thesis


MASS_KEYS = ("m1_ev", "m2_ev", "m3_ev", "delta_m21_sq_1e_minus5_ev2", "delta_m3l_sq_1e_minus3_ev2", "epsilon_c5")
ANGLE_KEYS = ("sin2_theta12", "sin2_theta13", "sin2_theta23")
MASS_HEADERS = ("Model", "m₁ (eV)", "m₂ (eV)", "m₃ (eV)", "Δm²₂₁ (10⁻⁵ eV²)", "Δm²₃ℓ (10⁻³ eV²)", "ε(C₅)")
ANGLE_HEADERS = ("Model", "sin² θ₁₂", "sin² θ₁₃", "sin² θ₂₃", "θ₁₂ (°)", "θ₁₃ (°)", "θ₂₃ (°)")
MASS_LATEX = ("Model", "$m_1$", "$m_2$", "$m_3$", r"$\Delta m^2_{21}$", r"$\Delta m^2_{3\ell}$", r"$\epsilon_{C_5}$")
ANGLE_LATEX = ("Model", r"$\sin^2\theta_{12}$", r"$\sin^2\theta_{13}$", r"$\sin^2\theta_{23}$",
               r"$\theta_{12}$", r"$\theta_{13}$", r"$\theta_{23}$")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def tabulated(folder, kind, donor):
    donor_title = thesis.donor_plot.model_label(donor)
    if kind == "mass":
        name = "table_B1_Dm2_observables.csv" if donor == "D_-2" else "table_B2_Am4_observables.csv"
        records = rows(folder/name)
        data = {r["model"]: [float(r[key]) for key in MASS_KEYS] for r in records}
    else:
        records = rows(folder/"table_B3_pmns_shared.csv")
        data = {}
        for record in records:
            if record["reference"] == donor:
                values = [float(record[key]) for key in ANGLE_KEYS]
                data[record["model"]] = values + [degrees(asin(sqrt(value))) for value in values]
    if set(data) != set(thesis.MODELS):
        raise ValueError(f"{donor_title}: expected all 16 {kind} rows in {folder}")
    return [(thesis.donor_plot.model_label(m), *data[m]) for m in thesis.MODELS]


def numeric(x):
    return f"{x:.8g}" if isinstance(x, float) else str(x)


def html_table(headers, data):
    head = "".join(f'<th scope="col">{escape(x)}</th>' for x in headers)
    body = "".join('<tr><th scope="row">'+escape(row[0])+"</th>" +
                   "".join(f'<td>{escape(numeric(x))}</td>' for x in row[1:])+"</tr>" for row in data)
    return f'<div class="wide"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def tex_number(value):
    s = f"{value:.7g}"
    if "e" in s:
        a, b = s.split("e")
        return rf"${a}\times10^{{{int(b)}}}$"
    return s


def write_latex(path, data, kind, donor):
    label = thesis.donor_plot.model_label(donor)
    units = (("", r"\multicolumn{3}{c}{(eV)}", r"($10^{-5}\,\mathrm{eV}^2$)", r"($10^{-3}\,\mathrm{eV}^2$)", "")
             if kind == "mass" else ("", "", "", "", "(deg)", "(deg)", "(deg)"))
    headers = MASS_LATEX if kind == "mass" else ANGLE_LATEX
    caption = (f"T3 neutrino {'mass' if kind == 'mass' else 'mixing'} observables after transferring the ordinary "
               f"Yukawas from {label}. The D(-2) conjugate matrix is shared by the six eligible models.")
    br = " " + r"\\"
    lines = [r"\begin{table}[tbp]", r"\caption{"+caption+"}", r"\centering", r"\footnotesize",
             r"\setlength{\tabcolsep}{2.5pt}", r"\begin{tabular}{lrrrrrr}", r"\hline",
             " & ".join(headers)+br, " & ".join(units)+br, r"\hline"]
    lines.extend(" & ".join([row[0], *(tex_number(x) for x in row[1:])])+br for row in data)
    lines.extend([r"\hline", r"\end{tabular}", r"\end{table}"])
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")


def write_compact(path, caption, columns, headers, data):
    lines = [r"\begin{table}[tbp]", r"\caption{"+caption+"}", r"\centering",
             r"\begin{tabular}{"+columns+"}", r"\hline"]
    lines.extend(" & ".join(row)+r" \\" for row in (headers, *data))
    lines.extend([r"\hline", r"\end{tabular}", r"\end{table}"])
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")


def chapter_tables(table_dir, output):
    fit = run.solver.chain.read_json(output/"fits/A_m4.json")
    inputs = fit["uv_inputs"]
    e_inputs = run.solver.chain.read_json(output/"fits/E_m4.json")["uv_inputs"]
    seed = fit["signature"]["benchmark"]
    gauge = [inputs[name] for name in ("gY", "g2", "g3")]
    masses = run.decode(inputs, "MF").diagonal().real
    common_mass = masses[0]
    diagonal = ", ".join(f"{x/common_mass:g}" for x in masses)
    portal_a, portal_e = (run.decode(state, "lambdaT3").item() for state in (inputs, e_inputs))
    portal_format = lambda z: f"{z.real:g}{z.imag:+g}i"
    initial = [
        (r"$g_Y,g_2,g_3$", ", ".join(f"{x:.5f}" for x in gauge)),
        (r"$M_F$", rf"$\mathrm{{diag}}({diagonal})$ multiplied by "+tex_number(common_mass)+" GeV"),
        (r"$m_H^2(\mu_{\mathrm{UV}})$", tex_number(fit["signature"]["mh2_uv"])+" GeV$^2$"),
        (r"$m_{S_1}^2,m_{S_2}^2$", ", ".join(tex_number(inputs[k]) for k in ("mS1Sq", "mS2Sq"))+" GeV$^2$"),
        (r"$\lambda_{T3}(\mu_{\mathrm{UV}})$", f"A(-4) {portal_format(portal_a)}, E(-4) {portal_format(portal_e)}"),
        ("New bilinear seed", f"{100*seed['bilinear_fraction']:g}\\% of the smaller scalar mass squared"),
        ("Ordinary Yukawa seed", f"Restricted fit plus {100*seed['yukawa_perturbation']:g}\\% complex perturbation"),
        ("Conjugate Yukawa seed", f"{100*seed['conjugate_fraction']:g}\\% of ordinary matrix norm where allowed"),
        ("Imaginary scalar inputs", f"{100*seed['scalar_phase_fraction']:g}\\% of the benchmark magnitude"),
    ]
    write_compact(table_dir/"table_4_1.tex", "UV inputs for the general T3 benchmark. The per-model files give the full tensors.",
                  "ll", ("Parameter", "Benchmark"), initial)
    groups = {}
    for model in thesis.MODELS:
        family, alpha = model.split("_")
        d1, d2, df = run.solver.chain.REPRESENTATIONS[family]
        rep = T3Representation(d1, d2, df, int(alpha))
        # The topology quartic has two Higgs legs and one of each heavy scalar.
        c2 = 3*(1.5+(d1*d1-1)/4+(d2*d2-1)/4)
        cy = 3*(.5+rep.y_s1**2+rep.y_s2**2)
        groups.setdefault((c2, cy), []).append(thesis.donor_plot.model_label(model))
    gauge_rows = [(", ".join(models), f"{c2:g}", f"{cy:g}", f"{c2*gauge[1]**2+cy*gauge[0]**2:.3f}")
                  for (c2, cy), models in groups.items()]
    write_compact(table_dir/"table_5_2.tex", r"Gauge coefficients for $G_\lambda=c_2g_2^2+c_Yg_Y^2$ at the UV scale.",
                  "lrrr", ("Models", "$c_2$", "$c_Y$", r"$G_\lambda$"), gauge_rows)
    directions = [("T1", r"$\gamma$", r"$\gamma^{-1/2}$", r"$\gamma^{-1/2}$"),
                  ("T2", r"$\gamma$", "$1$", r"$\gamma^{-1}$"),
                  ("T3", "$1$", r"$\gamma$", r"$\gamma^{-1}$")]
    write_compact(table_dir/"table_5_3.tex", "Compensated variations. The conjugate Yukawa follows the corresponding ordinary Yukawa.",
                  "lccc", ("Direction", r"$\lambda_{T3}$ factor", "$Y_1$ factor", "$Y_2$ factor"), directions)
    return ('<section><h2>Chapter 4 and 5 tables</h2><ul>'
            '<li><a href="tables/table_4_1.tex">4.1 UV inputs</a></li>'
            '<li><a href="tables/table_5_2.tex">5.2 Gauge running coefficients</a></li>'
            '<li><a href="tables/table_5_3.tex">5.3 Compensated variations</a></li></ul></section>')


def build(report, reference, output):
    table_dir = report/"tables"
    sections = []
    fits = rows(table_dir/"general_refits.csv")
    if len(fits) != len(thesis.MODELS):
        raise ValueError("Expected 16 individual refits")
    headings = ("Model", "Restricted fit χ²", "Expanded seed χ²", "Expanded refit χ²", "μS (GeV)", "Conjugate Yukawa",
                "C₅ shift with conjugate off (%)", "χ² with conjugate off")
    data = []
    for item in fits:
        values = [float(item[key]) for key in ("thesis_chi2", "expanded_chi2_before_refit", "expanded_chi2_after_refit", "mu_S_GeV")]
        shift = item["C5_shift_with_conjugate_zero"]
        record = run.solver.chain.read_json(output/"fits"/f"{thesis.tag(item['model'])}.json")
        off = record["conjugate_zero_at_fixed_refit"]
        data.append((thesis.donor_plot.model_label(item["model"]), *values, item["extra_yukawa"],
                     float(shift)*100 if shift else "", off["chi2"] if off else ""))
    sections.append('<section><h2>Individual refits</h2>'+html_table(headings, data)+'</section>')
    for i, (kind, donor) in enumerate((("mass", "D_-2"), ("mass", "A_-4"), ("angle", "A_-4"), ("angle", "D_-2")), 1):
        general = tabulated(table_dir, kind, donor)
        previous = tabulated(reference/"tables", kind, donor)
        headers = MASS_HEADERS if kind == "mass" else ANGLE_HEADERS
        differences = [(new[0], *(x-y for x, y in zip(new[1:], old[1:], strict=True)))
                       for new, old in zip(general, previous, strict=True)]
        write_latex(table_dir/f"table_B{i}.tex", general, kind, donor)
        name = thesis.donor_plot.model_label(donor)
        sections.append(f'<section><h2>B.{i} {name} donor {"masses" if kind == "mass" else "mixing"}</h2>'
                        +html_table(headers, general)
                        +'<details><summary>Restricted sequential rebuild</summary>'+html_table(headers, previous)+'</details>'
                        +'<details><summary>General minus restricted</summary>'+html_table(headers, differences)+'</details></section>')
    sections.append(chapter_tables(table_dir, output))
    page = '''<!doctype html><html lang="en"><head><meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>General T3 thesis tables</title>
<style>
body{font:16px/1.55 system-ui,sans-serif;color:#17283c;background:#f3f6fb;margin:0}
main{max-width:1150px;padding:2rem 1rem;margin:auto}h1,h2{line-height:1.15}
section{background:#fff;border:1px solid #d3deeb;border-radius:8px;padding:1rem;margin:1rem 0}
.wide{overflow:auto}table{border-collapse:collapse;width:100%;font-size:.88rem}
th,td{padding:.45rem .6rem;text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
th:first-child{text-align:left}thead{color:white;background:#244460}tbody tr:nth-child(even){background:#eef4fa}
summary{cursor:pointer;margin:1rem 0;color:#244460;font-weight:600}
</style></head><body><main><h1>General T3 thesis tables</h1>
<p>Sequential one-loop neutrino-mass calculation at 100 GeV. The individual fits allow complex Yukawas. In each donor transfer, the ordinary donor matrices are held fixed and the six eligible models share the D(−2) conjugate matrix.</p>
<p>The comparisons below use the previous restricted sequential rebuild as the reference. All masses and angles use the original Appendix B units.</p>
'''
    path = report/"T3_Thesis_General_Tables.html"
    path.write_text(page+"".join(sections)+"</main></body></html>\n", encoding="utf-8")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-dir", type=Path, default=run.REPORTS)
    parser.add_argument("--reference-report", type=Path, default=thesis.REPORTS)
    parser.add_argument("--output", type=Path, default=run.ROOT)
    args = parser.parse_args()
    print(build(args.report_dir, args.reference_report, args.output))


if __name__ == "__main__":
    main()
