"""Presentation-only symbol and TeXForm converters for the original reports."""
from __future__ import annotations
import json
import csv
import os
import shutil
import subprocess
from fractions import Fraction
from typing import Any
from functools import lru_cache
from pathlib import Path
import re
from Reports.ReportGeneration import latex_escape_text
from Lagrangian.model.SymbolicStudy import ROOT, FORMAT, REP, load_json, model_tag, su2_invariants

def require(ok, message):
    if not ok:raise RuntimeError(message)

def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

WOLFRAM_CONVERTER = r'''args=Rest[$ScriptCommandLine];
If[Length[args]!=2,Exit[2]];
input=args[[1]]; output=args[[2]];
text=Import[input,"Text"];
expr=ToExpression[text,InputForm];
parts=If[Head[expr]===Plus,List@@expr,{expr}];
tex=Map[ToString[TeXForm[#]]&,parts];
Export[output,<|"terms"->tex|>,"RawJSON"];
'''


def matchete_terms(input_path, output_json, wolframscript):
    if output_json.exists() and output_json.stat().st_mtime >= input_path.stat().st_mtime:
        cached = read_json(output_json)
        if isinstance(cached.get('terms'),list) and cached['terms']:
            return cached['terms']
    require(shutil.which(wolframscript) is not None,
            f'Wolfram converter required for typeset BSM Lagrangian: {wolframscript}')
    script = output_json.parent/'format_matchete_input.wl'
    script.write_text(WOLFRAM_CONVERTER,encoding='utf-8')
    p=subprocess.run([wolframscript,'-file',str(script),str(input_path),str(output_json)],
                     capture_output=True,text=True,errors='replace',check=False)
    require(p.returncode==0 and output_json.is_file(),
            f'Wolfram TeXForm conversion failed for {input_path}: {p.stderr[-1200:]} {p.stdout[-1200:]}')
    terms=read_json(output_json).get('terms')
    require(isinstance(terms,list) and terms and all(isinstance(x,str) and x for x in terms),
            f'No converted LaTeX terms: {output_json}')
    return terms


# Earlier saved RGBeta files export `report_betas` as InputForm, but do not
# necessarily contain `report_beta_latex`. Obtain TeXForm from exactly those
# saved beta expressions. This is formatting, NOT a new RGBeta calculation.
RGBETA_TEX_CONVERTER = r'''args=Rest[$ScriptCommandLine];
If[Length[args]!=2,Exit[2]];
input=args[[1]]; output=args[[2]];
payload=Import[input,"RawJSON"];
If[!AssociationQ[payload] || !KeyExistsQ[payload,"report_betas"],Exit[3]];
raw=payload["report_betas"];
If[!AssociationQ[raw],Exit[4]];
tex=Association@KeyValueMap[Function[{name,expression},
    name->ToString[TeXForm[ToExpression[expression,InputForm]]]],raw];
Export[output,<|"report_beta_latex"->tex|>,"RawJSON"];
'''


def obtain_beta_latex(payload, source, destination, wolframscript):
    """Use existing LaTeX if complete, otherwise typeset saved InputForm."""
    betas=payload.get('report_betas')
    require(isinstance(betas,dict) and betas, f'No RGEs in {source}')
    latex=payload.get('report_beta_latex')
    if isinstance(latex,dict) and all(isinstance(latex.get(k),str) and latex[k].strip() for k in betas):
        return latex
    cache=destination/'rgbeta_beta_latex.json'
    if cache.is_file() and cache.stat().st_mtime>=source.stat().st_mtime:
        old=read_json(cache).get('report_beta_latex')
        if isinstance(old,dict) and all(isinstance(old.get(k),str) and old[k].strip() for k in betas):
            return old
    require(shutil.which(wolframscript) is not None,
            f'Cannot format saved RGBeta InputForm without {wolframscript}: {source}')
    destination.mkdir(parents=True,exist_ok=True)
    script=destination/'format_saved_rgbeta.wl'
    script.write_text(RGBETA_TEX_CONVERTER,encoding='utf-8')
    result=subprocess.run([wolframscript,'-file',str(script),str(source),str(cache)],
                          capture_output=True,text=True,errors='replace',check=False)
    require(result.returncode==0 and cache.is_file(),
            f'RGBeta TeXForm conversion failed for {source}: '
            f'{result.stderr[-1500:]} {result.stdout[-1500:]}')
    latex=read_json(cache).get('report_beta_latex')
    require(isinstance(latex,dict) and all(isinstance(latex.get(k),str) and latex[k].strip() for k in betas),
            f'Incomplete converted beta LaTeX in {cache}')
    return latex

QUARTIC = re.compile(r'lambdaT3(?:General|Extra)Q([0-9]{6})I([0-9]+)')
MASS = re.compile(r'(?:mu|m)T3[A-Za-z0-9_]+')


def _registry():
    return json.loads((ROOT / 'RGE/running/rgbeta/QuarticRegistry.json').read_text(encoding='utf-8'))


@lru_cache(maxsize=1)
def _codes():
    """One deterministic label inventory for both Matchete Extra and RGBeta General.

    Read the existing registry, its Matchete basis aliases, the operator manifest,
    and saved model output. Source expressions are never changed. The files
    are only consulted to establish a stable shared presentation index.
    """
    codes: dict[str, set[int]] = {}

    def register(text):
        for match in QUARTIC.finditer(str(text)):
            codes.setdefault(match[1], set()).add(int(match[2]))

    registry = _registry()
    for model in registry['models'].values():
        for category in ('new_rgbeta_symbols', 'preexisting_rgbeta_symbols'):
            for item in model.get(category, []):
                if not isinstance(item, dict):
                    continue
                register(item.get('name', ''))
                # The Matchete alias can use I# for its invariant counter.
                alias = str(item.get('matchete_basis_name', ''))
                register(alias.replace('I#', 'I1'))
                for invariant in range(1, int(item.get('matchete_count', 1) or 1) + 1):
                    register(alias.replace('I#', 'I' + str(invariant)))

    manifest = ROOT / 'docs/general_scalar_trial_operator_manifest.json'
    if manifest.is_file():
        register(manifest.read_text(encoding='utf-8'))

    # Capture couplings present only in native Matchete output, including
    # aliases not listed as *new* RGBeta vertices. Bounded to saved model files.
    from Lagrangian.model.SymbolicStudy import DEFAULT_DATA_ROOT
    data_root = DEFAULT_DATA_ROOT
    if data_root.is_dir():
        for run_dir in sorted(data_root.iterdir()):
            if not run_dir.is_dir():
                continue
            for model_dir in sorted(run_dir.iterdir()):
                if not model_dir.is_dir():
                    continue
                for file in sorted(model_dir.glob('*.json')) + sorted(model_dir.glob('*.txt')):
                    # Do not read enormous native output files solely to build
                    # notation labels. They are still handled by fallback below.
                    if file.stat().st_size <= 8_000_000:
                        register(file.read_text(encoding='utf-8', errors='replace'))

    return {code: (i, len(indices) > 1)
            for i, (code, indices) in enumerate(sorted(codes.items()), 1)}


def generated_symbol(name):
    m = QUARTIC.fullmatch(name)
    if m:
        code = _codes().get(m[1])
        if not code:
            # Never block report generation for a legitimate saved native
            # interaction absent from the current registry. This fallback is
            # clearly distinguished from the consecutively indexed labels.
            return r'\lambda_{X_{\mathrm{u' + str(int(m[1])) + '}}}^{(' + m[2] + ')}'
        return r'\lambda_{X_{' + str(code[0]) + '}}' + ('^{(' + m[2] + ')}' if code[1] else '')
    if name in ('y1Conj', 'y2Conj'):
        return r'y_{' + name[1] + r'}^{\mathrm{conj}}'
    if MASS.fullmatch(name):
        prefix = r'\mu' if name.startswith('mu') else 'm'
        tail = name[2:] if name.startswith('mu') else name[1:]
        return prefix + r'_{\mathrm{' + tail.replace('_', r'\,') + '}}'
    return None


def format_general_latex(tex):
    names = {m[0] for m in QUARTIC.finditer(tex)} | {m[0] for m in MASS.finditer(tex)}
    names |= {n for n in ('y1Conj', 'y2Conj') if n in tex}
    for name in sorted(names, key=len, reverse=True):
        display = generated_symbol(name)
        if not display: continue
        safe = '{' + display + '}'
        for wrapper in ('text', 'mathrm', 'operatorname', 'texttt'):
            tex = tex.replace('\\' + wrapper + '{' + name + '}', safe)
        tex = re.sub(r'(?<![A-Za-z0-9_])' + re.escape(name) + r'(?![A-Za-z0-9_])',
                     lambda _: safe, tex)
    return tex


def field_content(counts):
    fields = (r'H', r'H^\dagger', r'S_1', r'S_1^\dagger', r'S_2', r'S_2^\dagger')
    return r'\,'.join('(' + f + ')^{' + str(n) + '}' if n > 1 else f
                      for f, n in zip(fields, counts) if n) or '1'


# Names already defined by the original common notation key.
ORIGINAL_DEFINITIONS = frozenset({
    'gY','g2','g3','yu','yd','ye','y1','y2','MF',
    'mS1Sq','mS2Sq','lambdaH','lambdaS1','lambdaS2',
    'lambdaH1','lambdaH2','lambdaH1Adj','lambdaH2Adj',
    'lambdaT3','lambda12','lambda12Adj','lambda12Cross',
    'lambdaS1Adj','lambdaS2Adj',
})

# Exact field content is taken from the internal symbol names. These entries
# are schematic until an explicit invariant contraction is available.
NAMED_QUARTICS = {
    'lambdaHHdagS1barS1bar': (r'(H^\dagger)^2(S_1^\dagger)^2', r'\lambda_7'),
    'lambdaHHdagS2S2': (r'(H^\dagger)^2S_2^2', r'\lambda_8'),
    'lambdaS1bar2S2bar2': (r'(S_1^\dagger)^2(S_2^\dagger)^2', r'\lambda_9'),
    'lambdaS1barS2S2bar2': (r'S_1^\dagger S_2(S_2^\dagger)^2', r'\lambda_{10}'),
    'lambdaS1S1bar2S2bar': (r'S_1(S_1^\dagger)^2S_2^\dagger', r'\lambda_{11}'),
    'lambdaHHdagS1barS2barCross': (r'HH^\dagger S_1^\dagger S_2^\dagger', r'\lambda_{12}'),
}

def _notation_symbol(name):
    from Reports.ReportGeneration import PAPER_SYMBOL_LATEX
    return generated_symbol(name) or PAPER_SYMBOL_LATEX.get(name) or r'\mathrm{' + latex_escape_text(name) + '}'


def notation_rows(models, encountered=()):
    """Complete additional-coupling index for the actual selected study.

    Registry entries supply field content and contraction. Every remaining
    encountered beta key or Lagrangian coupling is included, but unknown
    operator definitions are *not* invented.
    """
    registry = _registry()['models']
    found = set(str(x) for x in encountered if x)
    entries = {}
    for model in models:
        for category in ('new_rgbeta_symbols', 'preexisting_rgbeta_symbols'):
            for entry in registry[model].get(category, []):
                if not isinstance(entry, dict):
                    continue
                name = str(entry.get('name',''))
                if not name: continue
                entries.setdefault(name, entry)
                # Include native Matchete aliases separately when they arise
                # in the saved Lagrangian expression.
                alias = str(entry.get('matchete_basis_name',''))
                if alias and 'I#' in alias:
                    for i in range(1, int(entry.get('matchete_count',1) or 1)+1):
                        entries.setdefault(alias.replace('I#', 'I'+str(i)), entry)
        # No guessed couplings for models absent from this report.
    found.update(entries)
    rows=[]
    for name in sorted(found):
        if name in ORIGINAL_DEFINITIONS:
            continue
        symbol = _notation_symbol(name)
        if name in entries:
            entry=entries[name]
            content=field_content(entry.get('counts', []))
            contraction=str(entry.get('invariant','')).strip()
            detail=r'\texttt{' + latex_escape_text(name) + '}'
            if contraction:
                detail += r'; contraction: \texttt{' + latex_escape_text(contraction) + '}'
        elif name in NAMED_QUARTICS:
            content, symbol = NAMED_QUARTICS[name]
            detail=r'\texttt{' + latex_escape_text(name) + r'}; invariant contraction model-dependent'
        elif name == 'y1Conj':
            content=r'L\,F\,S_1^\dagger'
            detail=r'\texttt{y1Conj}; conjugate-scalar Yukawa'
        elif name == 'y2Conj':
            content=r'L\,F\,S_2^\dagger'
            detail=r'\texttt{y2Conj}; conjugate-scalar Yukawa'
        elif MASS.fullmatch(name):
            content=r'\mathrm{scalar\ bilinear}'
            detail=r'\texttt{' + latex_escape_text(name) + r'}; see native Lagrangian for contraction'
        elif re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',name):
            content=r'\text{definition unavailable in registry}'
            detail=r'\texttt{' + latex_escape_text(name) + r'}; symbolic running parameter'
        else:
            continue
        rows.append((symbol,content,detail))
    return rows


# Full-general symbolic report serialization (no native computation).
def link_to(target: Path, parent: Path) -> str:
    return Path(os.path.relpath(target, parent)).as_posix()


def report_one(row: dict[str, Any], report_dir: Path) -> None:
    model = row["model"]
    file = report_dir / "models" / (model_tag(model) + ".md")
    file.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"# T3 {model}: general-interaction symbolic results", ""]
    if "error" in row:
        lines += [f"**Unavailable:** {row['error']}", ""]
        file.write_text("\n".join(lines), encoding="utf-8")
        return
    d1, d2, df = REP[model.split("_")[0]]
    a = int(model.split("_")[1])
    lines += [
        f"Fields: S1=({d1},{Fraction(a, 2)}), S2=({d2},{Fraction(a + 2, 2)}), "
        f"F=({df},{Fraction(a + 1, 2)}) [SU(2) dimension, hypercharge].",
        "",
        f"Additional independent quartics: **{row['extra_quartics']}**; "
        f"additional complex bilinears: **{row['extra_bilinears']}**; "
        f"additional Yukawa: **{row['extra_yukawa'] or 'none'}**.",
        "",
        f"Heavy scalar mass basis: **{row['mass_basis']}**. "
        "General sequential matching: **not performed**. "
        "Matchete/RGBeta physical coupling dictionary: **not certified**.",
        "",
        "## Independent interaction inventory",
        "",
    ]
    lag = row["lagrangian"]
    lines += [f"- `{name}`" for name in lag["interactions"]]
    lines += [
        "", "## Complete BSM UV Lagrangian (native Matchete InputForm)", "",
        "The expression below includes BSM free fields and interactions; "
        "it excludes the pure Standard Model Lagrangian.", "",
        "```text", Path(lag["bsm_lagrangian_inputform_file"]).read_text(encoding="utf-8").strip(),
        "```", "", "## One-loop renormalisable beta functions", "",
        "RGBeta's report convention is `16*pi^2*dX/dln(mu)`. "
        "These are candidate native RGBeta expressions, not independently "
        "mapped/certified Matchete coefficients.", "",
    ]
    for stage in ("UV", "EFT1"):
        native = load_json(Path(row["rges"][stage]["path"]))
        lines += [f"### {stage}: {len(native['report_betas'])} beta functions", ""]
        for name, expr in native["report_betas"].items():
            lines += [f"**beta_{name}**", "", "```text", expr, "```", ""]
    lines += [
        "## Interpretation and limitations", "",
        "- UV RGEs include symmetry-allowed scalar quartics, bilinears, and the "
        "additional Yukawa where gauge invariance permits it.",
        "- EFT1 RGEs describe the renormalisable SM+S1+S2 theory; the heavy "
        "fermion and its Yukawas have been removed.",
        "- EFT1 higher-dimensional Wilson RGEs and final C5 have **not** been "
        "rederived with the full general interactions.",
        "- Mixed scalar mass terms require mass-basis diagonalisation for B(-1) "
        "and C(-1) before general matching.",
        "- The existing heavy-fermion flavour-mass parameterisation is not "
        "certified as the most general non-diagonal flavour mass basis.",
        "",
    ]
    file.write_text("\n".join(lines), encoding="utf-8")


def write_reports(
    selected: list[str],
    rows: list[dict[str, Any]],
    report_dir: Path,
    run_dir: Path,
) -> None:
    report_dir.mkdir(parents=True, exist_ok=True)
    for row in rows:
        report_one(row, report_dir)
    with (report_dir / "group_invariants.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["model", "field", "d_SU2", "Y", "C2_SU2", "T_SU2"])
        for model in selected:
            cls, alpha_s = model.split("_")
            a = int(alpha_s)
            d1, d2, df = REP[cls]
            for label, d, y in (
                ("S1", d1, Fraction(a, 2)),
                ("S2", d2, Fraction(a + 2, 2)),
                ("F", df, Fraction(a + 1, 2)),
            ):
                c2, t2 = su2_invariants(d)
                writer.writerow([model, label, d, str(y), c2, t2])
    with (report_dir / "summary.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["model", "status", "extra_quartics", "extra_bilinears",
                         "extra_yukawa", "uv_betas", "eft1_betas", "mass_basis", "cache", "error"])
        for r in rows:
            writer.writerow([r["model"], r["status"], r.get("extra_quartics"),
                             r.get("extra_bilinears"), r.get("extra_yukawa"),
                             r.get("rges", {}).get("UV", {}).get("beta_count"),
                             r.get("rges", {}).get("EFT1", {}).get("beta_count"),
                             r.get("mass_basis"), r.get("cache"), r.get("error")])
    summary = {
        "format": FORMAT,
        "model_count_requested": len(selected),
        "model_count_validated": sum("error" not in r for r in rows),
        "all_requested_models_validated": len(rows) == len(selected) and all("error" not in r for r in rows),
        "data_root": str(run_dir),
        "model_statuses": [{k: v for k, v in r.items() if k not in {"lagrangian", "rges"}}
                           for r in rows],
        "all_symmetry_allowed_interaction_inventory_required": True,
        "mass_eigenstate_sequential_matching_performed": False,
        "general_wilson_operator_rge_performed": False,
        "physical_matchete_rgbeta_mapping_certified": False,
        "standard_pipeline_reports_promoted_to_general": False,
    }
    (report_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    index = [
        "# Full general-interaction T3 symbolic study", "",
        f"Validated: **{summary['model_count_validated']}/{len(selected)}** model(s).", "",
        "The BSM UV Lagrangian and **UV/EFT1 renormalisable beta functions** "
        "come from the general-interaction Matchete/RGBeta workflows, not from "
        "the restricted `pipeline.py` matching outputs.", "",
        "The beta expressions contain their group-dependent coefficients, but "
        "no independent Matchete-to-RGBeta physical coupling-map or term-by-term "
        "group-factor identity is claimed. `group_invariants.csv` gives the "
        "exact SU(2) Casimirs and Dynkin indices as a separate representation check.", "",
        "**Not computed:** general-interaction threshold Wilson matching, "
        "EFT1 higher-dimensional Wilson RGEs, and final Weinberg C5. "
        "For B(-1)/C(-1), mixed scalar masses require diagonalisation.", "",
        "| Model | Extra quartics | Extra bilinears | Extra Yukawa | Status | Report |",
        "|---|---:|---:|---|---|---|",
    ]
    for r in rows:
        model = r["model"]
        index.append(
            f"| {model} | {r.get('extra_quartics', '—')} | "
            f"{r.get('extra_bilinears', '—')} | {r.get('extra_yukawa') or '—'} | "
            f"{r['status']} | [Detail](models/{model_tag(model)}.md) |"
        )
    index += ["", "See also [exact group invariants](group_invariants.csv) and "
              "[machine-readable status](summary.json).", ""]
    (report_dir / "README.md").write_text("\n".join(index), encoding="utf-8")


