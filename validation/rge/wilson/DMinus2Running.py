"""Calculate the one-generation direct Weinberg beta in general D(-2) EFT1.

Required first-stage producer:
    python -X utf8 -m validation.matching.scalar.RunGeneralDMinus2ScalarThreshold

This first-stage script must include the real-basis tensor-seed exporters in
Lagrangian/matching/Thresholds.wl (fermion-real-singlet mode) (both stage-1 matching and exports run
in the same kernel; no restricted theory is ever substituted).

Run from repository root:
    python -X utf8 -m validation.rge.wilson.DMinus2Running

Default mode calculates O(1/16pi^2) LLSS -> LLHH mixing for one generation.
For the exact PL Yukawa-pair full-flavour lift, use:
    python -B -m validation.rge.wilson.DMinus2Running --full-flavor --matching-dir PATH
Neither mode establishes a full LLSS self-RGE or S1/R/I hard threshold.
The neutral mass constraints are symbolic.
"""
from __future__ import annotations
import sys as _v59_sys

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[3]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys
from typing import Any

import sympy as sp
import re
from sympy.printing.mathematica import mathematica_code

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_DIR = ROOT / "output/general_sequential_pilot/D_m2_stage1"
EXPECTED_QUARTICS = {
    "lambdaT3ExtraQ000004I1", "lambdaT3ExtraQ000013I1",
    "lambdaT3ExtraQ001102I1", "lambdaT3ExtraQ020101I1",
    "lambdaT3ExtraQ110002I1",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing exact physical-basis input: {path}")
    doc = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(doc, dict):
        raise ValueError(f"Invalid JSON object: {path}")
    return doc


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=str)+"\n", encoding="utf-8")


def validate_seeds(output: Path, wilson: dict, quartic: dict) -> dict:
    from validation.matching.scalar.RunGeneralDMinus2ScalarThreshold import audit_stage1
    audit = audit_stage1(output)
    require(audit["status"] == "GeneralDMinus2RealMassBasisFermionThresholdVerified",
            "General D(-2) physical stage-1 audit failed")
    require(wilson.get("Status") == quartic.get("Status") == "Success",
            "A tensor seed is not successful")
    require(wilson.get("Model") == quartic.get("Model") == "D_-2",
            "A tensor seed belongs to another model")
    require(wilson.get("PhysicalScalarNames") == ["NewScalar1","T3S2R","T3S2I"],
            "Tree seed is not physical D(-2) field basis")
    require(quartic.get("PhysicalScalarNames") == ["H","NewScalar1","T3S2R","T3S2I"],
            "Quartic seed is not physical D(-2) field basis")
    terms = wilson.get("TreeWilsonTerms", [])
    require(len(terms) == wilson.get("TreeWilsonTermCount") == 8,
            "Expected eight tree-level LLSS terms from verified stage-1")
    qterms = quartic.get("ScalarQuarticTerms", [])
    require(bool(qterms) and len(qterms) == quartic.get("ScalarQuarticTermCount"),
            "Invalid real-basis quartic term inventory")
    qtext = "\n".join(x.get("TermInputForm", "") for x in qterms)
    missing = sorted(q for q in EXPECTED_QUARTICS if q not in qtext)
    require(not missing, "General D(-2) quartic missing from real basis: " + ",".join(missing))
    for coll in (terms, qterms):
        for record in coll:
            text = record.get("TermInputForm", "")
            require("Field[NewScalar2" not in text,
                    "An original complex S2 field entered the real-basis tensor seed")
            require("lambdaT3ExtraM000002I1" not in text,
                    "Off-diagonal holomorphic bilinear was not absorbed into masses")
    require(all(x.get("Chirality") in ("PL","PR") for x in terms),
            "Tree-level Wilson chirality not classified")
    for seed, term_key in ((wilson, "TreeWilsonTerms"),
                           (quartic, "ScalarQuarticTerms")):
        declared = {x.get("Name") for x in seed.get("CGRegistry", [])}
        references = set()
        from RGE.running.intermediate.tensors.QuarticTensorAdapter import _find_cg_calls
        for rec in seed[term_key]:
            references.update(call.name for call in _find_cg_calls(rec["TermInputForm"]))
        require(references <= declared,
                f"Same-kernel SU(2) CG registry incomplete: {sorted(references-declared)}")
    return {
        "real_scalar_field_content_verified": True,
        "fermion_threshold_verified": True,
        "tree_wilson_terms": len(terms),
        "left_chiral_terms": sum(x["Chirality"] == "PL" for x in terms),
        "right_chiral_terms": sum(x["Chirality"] == "PR" for x in terms),
        "scalar_quartic_terms": len(qterms),
        "all_five_additional_quartics_present": True,
        "same_kernel_cg_registries_complete": True,
    }


def compute_rge(output: Path) -> dict[str, Any]:
    work = output / "data/general_d_m2_eft1_rge"
    summary = work / "pilot_summary.json"
    result: dict[str, Any] = {
        "status": "Started", "model": "D_-2",
        "scope": "general real-basis D(-2) EFT1 one-generation one-loop LLSS-to-Weinberg mixing",
        "output_directory": str(output),
        "physical_mass_relations_imposed": False,
        "full_flavor_running_performed": False,
        "scalar_threshold_performed": False,
        "renormalisable_rgbeta_mapping_certified": False,
    }
    write_json(summary, result)
    try:
        wpath = output / "data/eft1_after_F_realbasis_wilson_tensor_seed.json"
        qpath = output / "data/eft1_after_F_realbasis_quartic_tensor_seed.json"
        wilson, quartic = read_json(wpath), read_json(qpath)
        result["seed_audit"] = validate_seeds(output, wilson, quartic)
        print("[D(-2)] General mass-basis EFT1 seeds and CG registries verified.",flush=True)

        from RGE.running.intermediate.tensors.FieldBasis import ScalarBasis
        from RGE.running.intermediate.tensors.GaugeGenerators import build_gauge_sectors
        from RGE.running.intermediate.tensors.WilsonTensorRGE import (
            WilsonRGEInputs, calculate_wilson_tensor_rge,
        )
        from RGE.running.intermediate.tensors.WilsonTensorRGE import with_collinear_anomalous_dimensions
        from RGE.running.intermediate.tensors.SMTensorBasis import build_sm_eft, build_sm_yukawa
        from RGE.running.intermediate.WilsonRGEConstruction import (
            weinberg_subspace_diagnostics,
        )
        from validation.rge.wilson.DMinus2Running import build_real_wilson
        from validation.rge.wilson.DMinus2Running import build_real_quartic
        # Gauge structure is equivalent to a neutral complex singlet *as a
        # real vector space*, even though R,I are physically distinct real
        # mass eigenfields. Hypercharge=0 => their gauge generators are zero.
        model = ScalarBasis.t3(3, sp.Integer(-1), 1, sp.Integer(0))
        sm_model, fb = build_sm_eft()
        l1, l2 = fb.global_index("L",1),fb.global_index("L",2)
        wc, used_y = build_real_wilson(wilson,(l1,l2))
        require(bool(wc.entries),"Real-basis PL Wilson tensor is identically zero")
        require(not any(wc.symmetry_residuals().values()),
                "Real-basis LLSS tensor violates index symmetries")
        require("y2Conj" in used_y and any(
            sp.Symbol("y2Conj") in v.free_symbols
            for v in wc.entries.values()),
            "Independent conjugate-scalar Yukawa absent from the nonzero PL Wilson tensor")
        qt = build_real_quartic(quartic)
        require(bool(qt.entries),"General scalar quartic tensor is zero")
        free = set().union(*(v.free_symbols for v in qt.entries.values()))
        seen_extra = {s.name for s in free if s.name in EXPECTED_QUARTICS}
        require(seen_extra == EXPECTED_QUARTICS,
                "General quartic lost in real tensor conversion: " +
                str(sorted(EXPECTED_QUARTICS-seen_extra)))
        print(f"[D(-2)] C: {len(wc.entries)} sparse components; "
              f"lambda: {len(qt.entries)} symmetric components.",flush=True)

        inp = WilsonRGEInputs(
            fermion_dimension=fb.dimension,
            yukawa=build_sm_yukawa(model,fb),
            quartic=qt,
            gauge_sectors=build_gauge_sectors(model,fb),
        )
        inp = with_collinear_anomalous_dimensions(model=model,inputs=inp)
        h = list(sm_model.block("H").indices)
        candidates = [
            (i,j,a,b)
            for i,j in combinations_with_replacement((l1,l2),2)
            for a,b in combinations_with_replacement(h,2)
        ]
        betas = {}
        for k,component in enumerate(candidates,1):
            entry = calculate_wilson_tensor_rge(
                model=model, inputs=inp, output_component=component,
                coefficient=wc, simplify_each=False,
            )
            if entry["total"] != 0:
                betas[component] = entry
            if k % 10 == 0:
                print(f"[D(-2)] Evaluated {k}/{len(candidates)} LLHH components.",flush=True)
        # The shared Weinberg template is evaluated on the SAME real H 1..4
        # coordinates; hence no extra normalisation is introduced here.
        class Context:
            pass
        context = Context()
        context.model = model
        context.fermion_basis = fb
        validation = weinberg_subspace_diagnostics(context,betas)
        rge_path = work/"weinberg_mixing_beta.json"
        payload = {
            "status": "Success" if validation["matches_weinberg_subspace"] else "WeinbergProjectionFailed",
            "operator": "one-generation LLSS -> LLHH",
            "loop": "16*pi^2*dC/dln(mu) = beta[C_tree]",
            "scalar_order": ["H_R1","H_I1","H_R2","H_I2",
                             "S1_R1","S1_I1","S1_R2","S1_I2","S1_R3","S1_I3",
                             "T3S2R","T3S2I"],
            "tree_wilson_component_count": len(wc.entries),
            "quartic_symmetric_component_count": len(qt.entries),
            "quartic_general_couplings_in_tensor": sorted(seen_extra),
            "yukawa_symbols_in_PL_boundary": sorted(used_y),
            "checked_LLHH_components": len(candidates),
            "nonzero_LLHH_beta_components": len(betas),
            "weinberg_subspace_validation": validation,
            "components": {
                ",".join(map(str,key)): {
                    name: sp.sstr(sp.factor(v))
                    for name,v in parts.items()
                }
                for key,parts in sorted(betas.items())
            },
            "full_flavor_transport_completed": False,
            "scalar_threshold_completed": False,
            "mass_eigenvalue_relations_imposed": False,
        }
        write_json(rge_path,payload)
        result["beta"] = {
            "path": str(rge_path),
            "LLHH_component_count": len(candidates),
            "nonzero_component_count": len(betas),
            "weinberg_subspace_validation": validation,
            "general_quartics_included": True,
            "extra_Yukawa_included": True,
        }
        require(validation["matches_weinberg_subspace"],
                "One-loop LLHH beta is not proportional to the Weinberg template")
        require(len(betas)>0,"No one-loop LLSS-to-LLHH mixing generated")
        result["status"] = "GeneralDMinus2RealBasisWeinbergBetaVerifiedOneGeneration"
        print("[D(-2)] One-generation general EFT1 Weinberg beta validated.",flush=True)
    except Exception as exc:
        result["status"]="Failed"
        result["error"]=f"{type(exc).__name__}: {exc}"
        print(f"ERROR: {result['error']}",file=sys.stderr)
    finally:
        write_json(summary,result)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=DEFAULT_DIR)
    args = parser.parse_args(argv)
    result = compute_rge(args.output.resolve())
    print(f"{result['status']} -> {args.output.resolve()/'data/general_d_m2_eft1_rge/pilot_summary.json'}")
    return 0 if result["status"] == "GeneralDMinus2RealBasisWeinbergBetaVerifiedOneGeneration" else 1



# Full-flavour lift of the one-generation reference; not a full LLSS self-RGE.
DEFAULT_MATCHING = ROOT / 'output/general_sequential_pilot/D_m2_stage1'
YUKAWAS = {'y1', 'y2', 'y2Conj'}
EXPECTED_PAIRS = {('y1', 'y2'), ('y1', 'y2Conj')}
BARRED_YUKAWA = re.compile(
    r'Bar\[Coupling\[(?P<name>y1|y2Conj|y2),\s*'
    r'\{Index\[(?P<external>[^,\]]+),\s*Flavor\],\s*'
    r'Index\[(?P<internal>[^,\]]+),\s*NFlavor\]\},\s*0\]\]'
)


def load(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f'Missing required D(-2) output: {path}')
    result = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(result, dict):
        raise ValueError(f'Expected a JSON object: {path}')
    return result


def save(path: Path, obj: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def pl_pair_inventory(seed: dict[str, Any]) -> dict[str, Any]:
    """Independently audit matched Yukawa-flavor contractions before lifting."""
    if seed.get('Status') != 'Success' or seed.get('Model') != 'D_-2':
        raise ValueError('Not a successful general D(-2) real-basis seed')
    if seed.get('PhysicalScalarNames') != ['NewScalar1', 'T3S2R', 'T3S2I']:
        raise ValueError('Scalar-field basis differs from verified D(-2) EFT1')
    terms = seed.get('TreeWilsonTerms', [])
    if len(terms) != 8 or seed.get('TreeWilsonTermCount') != 8:
        raise ValueError('Expected exactly eight verified tree Wilson terms')
    left = [t for t in terms if t.get('Chirality') == 'PL']
    if len(left) != 4 or sum(t.get('Chirality') == 'PR' for t in terms) != 4:
        raise ValueError('Expected four PL and four PR tree terms')
    audit = []
    pairs = set()
    for term in left:
        raw = term['TermInputForm']
        matches = list(BARRED_YUKAWA.finditer(raw))
        if len(matches) != 2:
            raise ValueError(
                f"PL term {term['Index']}: expected two barred indexed Yukawas, "
                f'found {len(matches)}; inspect raw Matchete flavor orientation'
            )
        # Ensure that NO other Yukawa factor escapes the indexed parser.
        all_couplings = re.findall(r'(?:Bar\[)?Coupling\[(y1|y2|y2Conj)\s*,', raw)
        if len(all_couplings) != 2:
            raise ValueError(f"PL term {term['Index']}: unparsed Yukawa factor")
        names = [m.group('name') for m in matches]
        pair = tuple(sorted(names, key=lambda v: ('y1', 'y2', 'y2Conj').index(v)))
        if pair not in EXPECTED_PAIRS:
            raise ValueError(f"PL term {term['Index']}: unexpected Yukawa pair {pair}")
        internal = {m.group('internal') for m in matches}
        external = [m.group('external') for m in matches]
        if len(internal) != 1 or external[0] == external[1]:
            raise ValueError(f"PL term {term['Index']}: inconsistent heavy/external flavor indices")
        pairs.add(pair)
        audit.append({
            'index': term['Index'], 'pair': list(pair),
            'heavy_index_dummy': next(iter(internal)),
            'external_flavor_dummies': external,
        })
    if pairs != EXPECTED_PAIRS:
        raise ValueError(f'Missing full-flavour Yukawa pair(s): {EXPECTED_PAIRS-pairs}')
    return {'status': 'Success', 'pl_terms': len(left),
            'unique_yukawa_pairs': [list(p) for p in sorted(pairs)],
            'terms': audit, 'heavy_flavor_mass': 'common MF (not a general mass matrix)'}


def beta_pair_coefficients(beta_string: str) -> dict[tuple[str, str], sp.Expr]:
    """Get exact coefficients multiplying conjugate(y_a) conjugate(y_b)/MF.

    This is extracted from the independently calculated ONE-GENERATION beta,
    not imposed from a guessed group-theory normalisation.
    """
    MF = sp.Symbol('MF')
    y1, y2, y2c = sp.symbols('y1 y2 y2Conj')
    phase = sp.Symbol('T3S2Phase')
    sym = {'MF': MF, 'y1': y1, 'y2': y2, 'y2Conj': y2c,
           'T3S2Phase': phase, 'conjugate': sp.conjugate, 'sqrt': sp.sqrt,
           'I': sp.I}
    parsed = sp.sympify(beta_string, locals=sym)
    # Physical mass-basis constraint |eta| = 1. No assumption on its angle.
    parsed = parsed.subs(sp.conjugate(phase), 1/phase)
    parsed = sp.cancel(parsed)
    b1, b2, bc = sp.symbols('yb1 yb2 yb2Conj')
    parsed = sp.expand(MF * parsed).xreplace({
        sp.conjugate(y1): b1,
        sp.conjugate(y2): b2,
        sp.conjugate(y2c): bc,
    })
    poly = sp.Poly(parsed, b1, b2, bc, domain='EX')
    expected = {(1,1,0): ('y1','y2'), (1,0,1): ('y1','y2Conj')}
    if set(poly.monoms()) != set(expected):
        raise ValueError(f'Unexpected Yukawa monomials in one-generation beta: {poly.monoms()}')
    result = {expected[m]: sp.simplify(poly.coeff_monomial(m)) for m in expected}
    if any(v == 0 or v.has(b1, b2, bc, MF, phase) for v in result.values()):
        raise ValueError('Beta coefficients retain Yukawas, MF or neutral-scalar phase')
    allowed_couplings = {'lambdaT3', 'lambdaT3ExtraQ020101I1'}
    other_symbols = set().union(*(v.free_symbols for v in result.values()))
    if {x.name for x in other_symbols} - allowed_couplings:
        raise ValueError('Unexpected couplings in the independently exported D(-2) Weinberg beta')
    return result


def format_kernel(a: str, b: str) -> str:
    return (f'Sum_r (conjugate({a}[p,r])*conjugate({b}[q,r]) + '
            f'conjugate({b}[p,r])*conjugate({a}[q,r]))/2')


def wolfram_y(name: str, external: str) -> str:
    return f'Bar[Coupling[{name}, {{{external}, Index[r, NFlavor]}}, 0]]'


def wolfram_kernel(name: str, a: str, b: str) -> str:
    ap, bq = wolfram_y(a, 'p'), wolfram_y(b, 'q')
    bp, aq = wolfram_y(b, 'p'), wolfram_y(a, 'q')
    return (f'{name}[p_, q_] := Module[{{r = Unique["nfl$"]}},\n'
            f'  Sum[({ap}*{bq} + {bp}*{aq})/2, {{r, 1, NF}}]\n];')


def wl_coupling(value: sp.Expr) -> str:
    code = mathematica_code(value)
    for name in ('lambdaT3ExtraQ020101I1','lambdaT3'):
        code = re.sub(rf'\b{re.escape(name)}\b', f'Coupling[{name}, {{}}, 0]', code)
    # Sympy conjugate -> Mathematica Conjugate; Matchete uses Bar for couplings.
    code = re.sub(r'Conjugate\[(Coupling\[[^\n]*?, \{\}, 0\])\]', r'Bar[\1]', code)
    return code


def wolfram_insertion(coeff: dict[tuple[str,str], sp.Expr], mu_hi: str, mu_low: str) -> str:
    c12 = wl_coupling(coeff[('y1','y2')])
    c1c = wl_coupling(coeff[('y1','y2Conj')])
    # Coefficients for full-flavor K are /MF. Their one-generation reduction
    # K -> conjugate(ya)*conjugate(yb) exactly.
    if not re.fullmatch('[A-Za-z][A-Za-z0-9]*',mu_hi+mu_low):
        raise ValueError('Scale symbols must be simple Wolfram names')
    return f'''(* General D(-2) direct EFT1 LLSS -> LLHH contribution.
   Verified against all four Matchete PL seed terms and one-generation beta.
   Coefficient is beta_16pi2 * Log[muLow/muHigh] -- NO hbar factor here.
   The lower scalar matching must carry this pure-SM contribution SEPARATELY,
   not include it as a heavy operator in the new one-loop scalar Match.
   This file alone does NOT execute scalar matching.
*)
ClearAll[EFT1D2C12, EFT1D2C1Conj, EFT1D2WilsonRunningHeavyInsertion,
  EFT1D2WilsonRunningWeinbergCoefficient, EFT1D2WilsonRunningMetadata];
If[!KeyExistsQ[GetCouplings[], {mu_hi}],
  DefineCoupling[{mu_hi}, SelfConjugate -> True];
];
If[!KeyExistsQ[GetCouplings[], {mu_low}],
  DefineCoupling[{mu_low}, SelfConjugate -> True];
];
{wolfram_kernel('EFT1D2C12', 'y1', 'y2')}
{wolfram_kernel('EFT1D2C1Conj', 'y1', 'y2Conj')}
EFT1D2WilsonRunningHeavyInsertion = 0;
EFT1D2WilsonRunningWeinbergCoefficient[p_, q_] :=
  Log[Coupling[{mu_low}, {{}}, 0]/Coupling[{mu_hi}, {{}}, 0]] *
  (({c12})*EFT1D2C12[p, q] + ({c1c})*EFT1D2C1Conj[p, q]) /
  Coupling[MF, {{}}, 0];
EFT1D2WilsonRunningMetadata = <|
  "Status" -> "PreparedNotYetMatched",
  "Model" -> "D_-2",
  "DirectWeinbergOnlyAtOneLoop" -> True,
  "FullLeptonFlavor" -> True,
  "HeavyOperatorInsertion" -> 0,
  "HbarFactorIncluded" -> False,
  "PhysicalMassEigenvalueRelationsImposed" -> False,
  "ScalarHardThresholdPerformed" -> False
|>;
'''


def calculate(matching: Path, mu_hi: str = 'MF', mu_low: str = 'MuScalar') -> dict[str, Any]:
    source = matching / 'data/general_d_m2_eft1_rge/weinberg_mixing_beta.json'
    seed_path = matching / 'data/eft1_after_F_realbasis_wilson_tensor_seed.json'
    stage1 = matching / 'data/general_d_m2_stage1_summary.json'
    resultdir = matching / 'data/general_d_m2_full_flavor'
    summarypath = resultdir / 'pilot_summary.json'
    state: dict[str, Any] = {'status': 'Started', 'model': 'D_-2',
        'scope': 'fixed-one-loop full-lepton-flavour direct LLSS-to-Weinberg running',
        'full_flavor_direct_running_performed': False,
        'full_wilson_self_rge_performed': False,
        'scalar_hard_threshold_performed': False,
        'physical_scalar_mass_relations_imposed': False,
        'general_renormalisable_rgbeta_mapping_certified': False}
    save(summarypath, state)
    try:
        if load(stage1).get('status') != 'GeneralDMinus2RealMassBasisFermionThresholdVerified':
            raise ValueError('Physical D(-2) first threshold not verified')
        beta = load(source)
        val = beta.get('weinberg_subspace_validation', {})
        if (beta.get('status') != 'Success' or not val.get('matches_weinberg_subspace')
            or val.get('failure_count') != 0 or beta.get('checked_LLHH_components') != 30
            or beta.get('nonzero_LLHH_beta_components') != 10):
            raise ValueError('One-generation Weinberg beta has not passed the reference validation')
        pair_inventory = pl_pair_inventory(load(seed_path))
        coeffs = beta_pair_coefficients(val['beta_kappa_16pi2'])
        # Require exactly the two mixed seed pairs to be present in beta.
        if set(coeffs) != {tuple(pair) for pair in pair_inventory['unique_yukawa_pairs']}:
            raise ValueError('One-generation beta and Matchete pair inventories disagree')
        MF = sp.Symbol('MF', nonzero=True)
        y1,y2,yc=sp.symbols('y1 y2 y2Conj')
        ref = sp.sympify(val['beta_kappa_16pi2'], locals={
            'MF': MF,'y1': y1,'y2':y2,'y2Conj':yc,
            'T3S2Phase': sp.Symbol('T3S2Phase'), 'conjugate':sp.conjugate,
            'sqrt':sp.sqrt})
        ph = sp.Symbol('T3S2Phase')
        ref = ref.subs(sp.conjugate(ph), 1/ph)
        reduced = sum(coeffs[pair]*sp.conjugate({'y1': y1,'y2': y2,'y2Conj':yc}[pair[0]])*
            sp.conjugate({'y1': y1,'y2': y2,'y2Conj':yc}[pair[1]])/MF for pair in coeffs)
        if sp.simplify(ref-reduced) != 0:
            raise ValueError('Full flavor lift fails one-generation reduction')
        if mu_hi == mu_low:
            raise ValueError('Supply distinct symbolic scale names; equal-scale test is internal')
        beta_items = [
            {'pair': list(pair), 'coefficient': sp.sstr(value),
             'flavor_kernel': format_kernel(*pair),
             'beta_term': f'({sp.sstr(value)})/MF * K_{pair[0]}_{pair[1]}[p,q]'}
            for pair,value in coeffs.items()
        ]
        full_beta = ' + '.join(x['beta_term'] for x in beta_items)
        log_ratio = f'log({mu_low}/{mu_hi})'
        result = {
            'status': 'Success', 'model': 'D_-2',
            'source_one_generation_beta': val['beta_kappa_16pi2'],
            'phase_constraint_applied': 'T3S2Phase*conjugate(T3S2Phase)=1',
            'power_counting': '16*pi^2*d(kappa_W[p,q])/dlnmu = beta16[p,q]',
            'mass_convention': 'common MF for NFlavor; nondegenerate fermion masses not implemented',
            'lepton_flavor_indices': ['p','q'], 'internal_fermion_flavor': 'r',
            'independent_mixed_kernels': beta_items,
            'full_flavor_beta_tensor': full_beta,
            'mu_high': mu_hi, 'mu_low': mu_low, 'log_ratio': log_ratio,
            'direct_one_loop_correction': f'({full_beta})*({log_ratio})/(16*pi**2)',
            'one_generation_reduction_matches': True,
            'symmetric_under_external_flavor_exchange': True,
            'equal_scale_running_vanishes': True,
            'pl_seed_audit': pair_inventory,
            'real_scalar_hard_threshold_performed': False,
            'all_scalar_masses_equal_assumed': False,
            'physical_scalar_mass_relations_imposed': False,
        }
        save(resultdir/'full_flavor_direct_running.json', result)
        wlpath=resultdir/'full_flavor_weinberg_insertion.wl'
        wlpath.write_text(wolfram_insertion(coeffs,mu_hi,mu_low),encoding='utf-8')
        mass_info=load(matching/'scalar_mass_basis.json')
        if (mass_info.get('RealFields') != ['T3S2R','T3S2I']
            or mass_info.get('RealMassSquared') != 'MS2^2-2*Abs[kappa]'
            or mass_info.get('ImagMassSquared') != 'MS2^2+2*Abs[kappa]'):
            raise ValueError('Real scalar mass splitting differs from verified D(-2) first stage')
        wxfs = [
          'eft1_after_F_realbasis_tree.wxf',
          'eft1_after_F_realbasis_loop.wxf',
          'eft1_after_F_realbasis_transition_tree.wxf',
          'eft1_after_F_realbasis_transition_full.wxf',
        ]
        absent=[name for name in wxfs if not (matching/'data'/name).is_file()]
        if absent:
            raise FileNotFoundError('Missing exact physical EFT1 continuation WXF(s): '+', '.join(absent))
        preflight={
          'status':'FullFlavorDirectInsertionPrepared_ScalarHardThresholdNotRun',
          'input_eft1_continuation_files': [str(matching/'data'/name) for name in wxfs],
          'running_insertion_file':str(wlpath),
          'scalar_matching_integrate_out':['NewScalar1','T3S2R','T3S2I'],
          'scalar_masses_matchete':['MS1','T3S2RMass','T3S2IMass'],
          'real_mass_squared':'MS2^2-2*Abs[kappa]',
          'imag_mass_squared':'MS2^2+2*Abs[kappa]',
          'phase_constraint':'Abs[eta]=1; kappa/eta^2=Abs[kappa]',
          'physical_mass_relations_imposed':False,
          'scalar_hard_threshold_performed':False,
          'insertion_is_pure_SM_and_is_not_to_be_one_loop_matched':True,
          'insertion_coefficient_omits_hbar':True,
        }
        save(resultdir/'scalar_threshold_preflight.json',preflight)
        state.update(status='GeneralDMinus2FullFlavorDirectRunningPrepared',
                     full_flavor_direct_running_performed=True,
                     full_wilson_self_rge_performed=False,
                     scalar_hard_threshold_performed=False,
                     scalar_threshold_insertion_prepared=True,
                     scalar_threshold_preflight_path=str(resultdir/'scalar_threshold_preflight.json'),
                     full_flavor_running_path=str(resultdir/'full_flavor_direct_running.json'),
                     scalar_threshold_insertion_path=str(wlpath),
                     pl_seed_audit=pair_inventory)
    except Exception as exc:
        state.update(status='Failed',error=f'{type(exc).__name__}: {exc}')
    save(summarypath,state)
    return state


def full_flavor_main(argv: list[str] | None = None) -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matching-dir',type=Path,default=DEFAULT_MATCHING)
    parser.add_argument('--mu-high',default='MF')
    parser.add_argument('--mu-low',default='MuScalar')
    args=parser.parse_args(argv)
    result=calculate(args.matching_dir.resolve(),args.mu_high,args.mu_low)
    print(f"{result['status']} -> {args.matching_dir.resolve()/'data/general_d_m2_full_flavor/pilot_summary.json'}")
    if result['status']=='Failed':print(result.get('error'))
    return 0 if result['status']=='GeneralDMinus2FullFlavorDirectRunningPrepared' else 1





# GeneralDMinus2RealTensor independent reference
generaldminus2realtensor__doc = 'Exact real-field adapters for the D(-2) fermion-first intermediate EFT.\n\nRead the matched Matchete InputForm and same-kernel CG tensor registries.\nScalar ordering: (H_R,H_I) interleaved (1..4), S1 triplet real\ncoordinates (5..10), the PHYSICAL neutral singlets T3S2R=11, T3S2I=12.\n\nThis is not the old complex-NewScalar2 adapter.  The two neutral singlets\nare treated as independent REAL field components, with no 1/sqrt(2) factor\nadded a second time. Phase spurions are kept symbolic and unnormalised.\n'

from dataclasses import dataclass
from itertools import product
from math import factorial
import re
from typing import Any

import sympy as sp

FIELD_DIMS = {"H": 2, "NewScalar1": 3, "T3S2R": 1, "T3S2I": 1}
REAL_SINGLET_INDICES = {"T3S2R": 11, "T3S2I": 12}
PHASE = "T3S2Phase"
YUKAWAS = {"y1", "y2", "y2Conj"}


@dataclass(frozen=True)
class FieldLeg:
    name: str
    dummy: str | None
    rep: str | None
    barred: bool


def bracket_end(source: str, open_at: int) -> int:
    if source[open_at] != "[":
        raise ValueError("Expected opening bracket")
    count = 0
    for at in range(open_at, len(source)):
        if source[at] == "[":
            count += 1
        elif source[at] == "]":
            count -= 1
            if count == 0:
                return at
    raise ValueError("Unbalanced Mathematica brackets")


def split_args(text: str) -> list[str]:
    result: list[str] = []
    start = 0
    sq = brace = par = 0
    for i, ch in enumerate(text):
        if ch == "[": sq += 1
        elif ch == "]": sq -= 1
        elif ch == "{": brace += 1
        elif ch == "}": brace -= 1
        elif ch == "(": par += 1
        elif ch == ")": par -= 1
        elif ch == "," and not (sq or brace or par):
            result.append(text[start:i].strip())
            start = i + 1
    result.append(text[start:].strip())
    return result


def unwrap_bar(text: str) -> tuple[str, bool]:
    text = text.strip()
    if text.startswith("Bar[") and bracket_end(text, 3) == len(text) - 1:
        return text[4:-1], True
    return text, False


def read_index(item: str) -> tuple[str, str]:
    item, _ = unwrap_bar(item)
    if not item.startswith("Index[") or bracket_end(item, 5) != len(item)-1:
        raise ValueError(f"Not an Index[...]: {item[:100]}")
    parts = split_args(item[6:-1])
    if len(parts) != 2:
        raise ValueError("Expected two Index arguments")
    rep, _ = unwrap_bar(parts[1])
    return parts[0], rep


def scalar_legs(text: str, count: int) -> tuple[FieldLeg, ...]:
    """Find full physical Field[...,Scalar,...] factors, including Bar[Field]."""
    legs: list[FieldLeg] = []
    pos = 0
    while (at := text.find("Field[", pos)) != -1:
        stop = bracket_end(text, at + 5)
        args = split_args(text[at + 6:stop])
        if len(args) >= 3 and args[1] == "Scalar":
            name = args[0]
            if name not in FIELD_DIMS:
                raise ValueError(f"Unknown scalar in matched EFT1: {name}")
            inds = args[2]
            if not inds.startswith("{") or not inds.endswith("}"):
                raise ValueError("Non-list scalar indices")
            contents = inds[1:-1].strip()
            if contents:
                index_list = split_args(contents)
                if len(index_list) != 1:
                    raise ValueError("Expected at most one scalar SU(2) index")
                dummy, rep = read_index(index_list[0])
            else:
                dummy = rep = None
            barred = False
            if at >= 4 and text[at-4:at] == "Bar[":
                barred = bracket_end(text, at-1) == stop+1
            if name in REAL_SINGLET_INDICES and dummy is not None:
                raise ValueError("Real D(-2) singlet incorrectly has SU(2) index")
            if name in ("H", "NewScalar1") and dummy is None:
                raise ValueError("Missing gauge index for complex multiplet")
            # Matchete prints repeated identical fields as powers, e.g.
            # Field[T3S2R, Scalar, {}, {}]^4.  One textual Field is then
            # FOUR tensor legs.  Likewise for Bar[Field[...]]^n.
            outer_stop = stop + (1 if barred else 0)
            power_match = re.match(r"\^([0-9]+)", text[outer_stop + 1:])
            multiplicity = int(power_match.group(1)) if power_match else 1
            if not 1 <= multiplicity <= 4:
                raise ValueError(f"Invalid physical scalar monomial power {multiplicity}")
            legs.extend([FieldLeg(name, dummy, rep, barred)] * multiplicity)
        pos = stop + 1
    if len(legs) != count:
        raise ValueError(f"Expected {count} scalar legs, found {len(legs)}")
    return tuple(legs)


def scalar_coordinates(leg: FieldLeg, component: int) -> tuple[tuple[int, sp.Expr], ...]:
    """Expand one physical scalar field in the RGE's real-coordinate basis."""
    if leg.name in REAL_SINGLET_INDICES:
        if component != 1:
            raise ValueError("Real singlet has only component 1")
        return ((REAL_SINGLET_INDICES[leg.name], sp.S.One),)
    d = FIELD_DIMS[leg.name]
    if not (1 <= component <= d):
        raise ValueError("Scalar component outside SU(2) irrep")
    first = 1 if leg.name == "H" else 5
    r = first + 2*(component-1)
    root2 = sp.sqrt(2)
    return ((r, 1/root2), (r+1, (-sp.I if leg.barred else sp.I)/root2))


def _coupling_name(text: str) -> str:
    if not text.startswith("Coupling[") or bracket_end(text, 8) != len(text)-1:
        raise ValueError(f"Unrecognized coupling term: {text[:100]}")
    args = split_args(text[9:-1])
    if len(args) < 1 or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*|[\w\\\[\]]+", args[0]):
        raise ValueError(f"Bad Matchete coupling name: {args[0] if args else text}")
    name = args[0]
    # SymPy cannot read Mathematica's explicit escaped symbol spelling.
    return {r"\[Lambda]": "lambdaSM", "λ": "lambdaSM"}.get(name, name)


def scalar_prefactor(text: str) -> tuple[sp.Expr, tuple[str, ...]]:
    """Remove Field/CG/NCM, retaining every Coupling, Bar and phase exactly.

    Reject any other unparsed Mathematica function instead of silently
    assigning a numerical normalization to an unknown term.
    """
    out: list[str] = []
    seen: list[str] = []
    at = 0
    while at < len(text):
        consumed = False
        for prefix, placeholder, is_bar in (
            ("Bar[Coupling[", "coupling", True),
            ("Coupling[", "coupling", False),
            ("Bar[CG[", "one", True),
            ("CG[", "one", False),
            ("Bar[Field[", "one", True),
            ("Field[", "one", False),
            ("NCM[", "one", False),
        ):
            if not text.startswith(prefix, at):
                continue
            outer_open = at + (3 if is_bar else prefix.index("["))
            stop = bracket_end(text, outer_open)
            if is_bar:
                inside = text[outer_open+1:stop]
                # Bar wraps the complete object, not just its first argument.
                if inside.startswith("Coupling["):
                    name = _coupling_name(inside)
                    out.append(f"conjugate({name})")
                    seen.append(name)
                else:
                    out.append("1")
            else:
                if placeholder == "coupling":
                    name = _coupling_name(text[at:stop+1])
                    seen.append(name)
                    out.append(name)
                else:
                    out.append("1")
            at = stop + 1
            consumed = True
            break
        if not consumed:
            out.append(text[at])
            at += 1
    cleaned = "".join(out)
    if "Field[" in cleaned or "CG[" in cleaned or "Coupling[" in cleaned:
        raise ValueError("Unremoved Matchete object in prefactor")
    if "T3S2Phase[" in cleaned:
        raise ValueError("Phase not converted to a registered Matchete Coupling")
    while (match := re.search(r"Sqrt\[([^\[\]]+)\]", cleaned)):
        cleaned = cleaned[:match.start()] + f"sqrt({match.group(1)})" + cleaned[match.end():]
    cleaned = cleaned.replace("^", "**")
    try:
        value = sp.sympify(cleaned, locals={"conjugate": sp.conjugate, "sqrt": sp.sqrt, "I": sp.I})
    except (ValueError, TypeError, SyntaxError, sp.SympifyError) as exc:
        raise ValueError(f"Cannot parse physical EFT1 coefficient: {cleaned[:160]}") from exc
    return sp.simplify(value), tuple(seen)


def _expanded_cg_calls(text: str, calls: tuple | list) -> tuple:
    """Retain multiplicities of Matchete CG[...]^n factors.

    The project CG parsers return each textual CG occurrence once. Powers of
    contractions therefore need expansion just like powers of scalar fields.
    An outer Bar[CG[...]] conjugates the entire CG (as opposed to CG[Bar[name],...]).
    """
    from dataclasses import replace

    positions: list[tuple[int, int]] = []
    at = 0
    while (start := text.find("CG[", at)) != -1:
        stop = bracket_end(text, start + 2)
        outer_bar = (
            start >= 4 and text[start - 4:start] == "Bar["
            and stop + 1 < len(text) and text[stop + 1] == "]"
        )
        last = stop + (1 if outer_bar else 0)
        match = re.match(r"\^([0-9]+)", text[last + 1:])
        multiplicity = int(match.group(1)) if match else 1
        if not 1 <= multiplicity <= 4:
            raise ValueError(f"Invalid CG tensor power {multiplicity}")
        positions.append((multiplicity, outer_bar))
        at = stop + 1
    if len(positions) != len(calls):
        raise ValueError("CG parser and physical-basis CG multiplicity disagree")
    out = []
    for call, (multiplicity, outer_bar) in zip(calls, positions):
        adjusted = replace(call, conjugated=not call.conjugated) if outer_bar else call
        out.extend([adjusted] * multiplicity)
    return tuple(out)


def _l_indices(term: str) -> tuple[str, str]:
    hits = re.findall(
        r"(?:Bar\[)?Field\[l,\s*Fermion,\s*\{Index\[([^,\]]+),\s*SU2L\[fund\]\]",
        term,
    )
    dummies = list(dict.fromkeys(hits))
    if len(dummies) != 2:
        raise ValueError(f"Two distinct external lepton SU(2) dummies required; got {dummies}")
    return dummies[0], dummies[1]


def _assignment_ranges(legs: tuple[FieldLeg, ...]) -> tuple[list[tuple[str,str]], list[range]]:
    keys: list[tuple[str, str]] = []
    ranges: list[range] = []
    for leg in legs:
        if leg.dummy is None:
            continue
        key = (leg.dummy, leg.rep)
        if key not in keys:
            keys.append(key)
            ranges.append(range(1, FIELD_DIMS[leg.name] + 1))
        elif FIELD_DIMS[leg.name] != len(ranges[keys.index(key)]):
            raise ValueError(f"Inconsistent SU(2) component dimensions for {key}")
    return keys, ranges


def build_real_quartic(seed: dict[str, Any]):
    """Return project SparseQuarticTensor with V4=lambda_abcd phi^4/4!."""
    from RGE.running.intermediate.tensors.QuarticTensorAdapter import SparseQuarticTensor, _find_cg_calls, _cg_value
    from RGE.running.intermediate.MatcheteParsing import load_cg_registry
    registry = load_cg_registry(seed)
    poly: dict[tuple[int, int, int, int], sp.Expr] = {}
    terms = seed.get("ScalarQuarticTerms", [])
    if not terms or seed.get("ScalarQuarticTermCount") != len(terms):
        raise ValueError("Missing or inconsistent physical scalar quartic seed")
    for record in terms:
        term = record["TermInputForm"]
        legs = scalar_legs(term, 4)
        cg_calls = _expanded_cg_calls(term, _find_cg_calls(term))
        prefactor, names = scalar_prefactor(term)
        nonphase = [name for name in names if name != PHASE]
        if len(nonphase) != 1:
            raise ValueError(f"Quartic term {record['Index']} must contain exactly one potential coupling; got {names}")
        keys, ranges = _assignment_ranges(legs)
        for values in product(*ranges):
            assign = dict(zip(keys, values))
            cg = sp.S.One
            for call in cg_calls:
                cg *= _cg_value(call, registry, assign)
            if cg == 0:
                continue
            leg_expansions = [
                scalar_coordinates(leg, 1 if leg.dummy is None else assign[(leg.dummy, leg.rep)])
                for leg in legs
            ]
            for opts in product(*leg_expansions):
                key = tuple(sorted(index for index, _ in opts))
                # Quartic InputForm is from L_4, while beta uses V_4=-L_4.
                contribution = -prefactor * cg * sp.prod(factor for _, factor in opts)
                poly[key] = poly.get(key, sp.S.Zero) + contribution
    entries = {}
    for key, val in poly.items():
        v = sp.simplify(val * sp.prod(factorial(key.count(x)) for x in set(key)))
        if v != 0:
            entries[key] = v
    return SparseQuarticTensor(entries)


def build_real_wilson(seed: dict[str, Any], lepton_indices: tuple[int, int]):
    """Return projected C_ijab for the matched PL two-lepton operators."""
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import SparseWilsonTensor, _find_wilson_cg_calls, _wilson_cg_value, load_wilson_cg_registry
    registry = load_wilson_cg_registry(seed)
    terms = seed.get("TreeWilsonTerms", [])
    if not terms or seed.get("TreeWilsonTermCount") != len(terms):
        raise ValueError("Missing or inconsistent real-basis Wilson seed")
    if any(rec.get("Chirality") not in {"PL", "PR"} for rec in terms):
        raise ValueError("Unclassified chirality in D(-2) Wilson seed")
    selected = [rec for rec in terms if rec["Chirality"] == "PL"]
    if not selected:
        raise ValueError("No left-chiral matched D(-2) Wilson seed")
    entries: dict[tuple[int,int,int,int], sp.Expr] = {}
    used_yukawas: set[str] = set()
    for rec in selected:
        term = rec["TermInputForm"]
        legs = scalar_legs(term, 2)
        labels = _l_indices(term)
        cg_calls = _expanded_cg_calls(term, _find_wilson_cg_calls(term))
        pref, couplings = scalar_prefactor(term)
        yukawas = [name for name in couplings if name in YUKAWAS]
        if len(yukawas) != 2 or any(x not in YUKAWAS|{PHASE,"MF"} for x in couplings):
            raise ValueError(f"Unrecognised PL Wilson prefactor in term {rec['Index']}: {couplings}")
        mf = sp.Symbol("MF")
        if not pref.has(mf) or sp.simplify(pref*mf).has(mf):
            raise ValueError("Matched Wilson term does not scale as precisely 1/MF")
        used_yukawas.update(yukawas)
        keys, ranges = _assignment_ranges(legs)
        for l1 in (1, 2):
            for l2 in (1, 2):
                for vals in product(*ranges):
                    assign = { (labels[0], "SU2L[fund]"): l1,
                               (labels[1], "SU2L[fund]"): l2 }
                    for key, value in zip(keys, vals):
                        if key in assign and assign[key] != value:
                            raise ValueError("A lepton SU(2) index reused inconsistently")
                        assign[key] = value
                    cg = sp.S.One
                    for call in cg_calls:
                        cg *= _wilson_cg_value(call, registry, assign)
                    if cg == 0:
                        continue
                    expansions = [scalar_coordinates(leg, 1 if leg.dummy is None else assign[(leg.dummy, leg.rep)]) for leg in legs]
                    for opts in product(*expansions):
                        i, j = lepton_indices[l1-1], lepton_indices[l2-1]
                        a, b = opts[0][0], opts[1][0]
                        key = (i,j,a,b)
                        entries[key] = entries.get(key,sp.S.Zero) + pref*cg*opts[0][1]*opts[1][1]
    return SparseWilsonTensor(entries).symmetrized(), used_yukawas

# Real-Cartesian source component adapters
from collections import defaultdict
from itertools import product
from math import factorial
from typing import Any, Mapping

import sympy as sp

from validation.conventions.group_theory.quartic_basis_algebra import exact, normalized_record, same_species_symmetry

SPECIES = ('H', 'Hdag', 'S1', 'S1dag', 'S2', 'S2dag')
MODEL_DIMS = {'A': (1, 3), 'B': (2, 2), 'C': (2, 2),
              'D': (3, 1), 'E': (3, 3)}

class CartesianConversionError(ValueError):
    pass


def _clean(x: sp.Expr) -> sp.Expr:
    y = sp.simplify(sp.expand(x))
    if y.free_symbols or y.has(sp.zoo, sp.oo, -sp.oo, sp.nan):
        raise CartesianConversionError(f'Unresolved or nonfinite coefficient: {y}')
    return y


def _real(x: sp.Expr) -> sp.Expr:
    y = _clean(sp.expand_complex(x))
    if sp.simplify(sp.im(y)) != 0:
        raise CartesianConversionError(f'Coefficient not real: {x}')
    return sp.simplify(sp.re(y))


def _species_slot(model: str, species: int, component: int) -> tuple[int, int, bool]:
    if model[0] not in MODEL_DIMS:
        raise CartesianConversionError(f'Unknown representation: {model}')
    d1, d2 = MODEL_DIMS[model[0]]
    group, conj = species // 2, species % 2 == 1
    dim = (2, d1, d2)[group]
    if component < 0 or component >= dim:
        raise CartesianConversionError('Component outside SU(2) representation')
    offset = (0, 4, 4 + 2*d1)[group] + 2*component
    return offset, offset + 1, conj


def _expand_field_product(model: str, species: list[int], components: tuple[int,...]):
    """Return P(x) as a sparse, 4th-degree, sorted-monomial coefficient map."""
    partial = {(): sp.Integer(1)}
    invroot = 1/sp.sqrt(2)
    for s, component in zip(species, components):
        r, im, conj = _species_slot(model, s, component)
        terms = ((r, invroot), (im, -sp.I*invroot if conj else sp.I*invroot))
        following = defaultdict(lambda: sp.Integer(0))
        for indices, coefficient in partial.items():
            for idx, fac in terms:
                key = tuple(sorted((*indices, idx)))
                following[key] += coefficient * fac
        partial = following
    return {k: _clean(v) for k,v in partial.items() if _clean(v) != 0}


def _offset(indices: tuple[int,...], dims: tuple[int,...]) -> int:
    out = 0
    for i,d in zip(indices,dims):
        out = out*d+i
    return out


def _canonical(value: sp.Expr) -> str:
    return str(sp.simplify(value))


def convert_record(model: str, record: Mapping[str, Any]) -> dict[str,Any]:
    """Convert one native Matchete quartic record to sparse Cartesian responses.

    The resulting two directions are for Re(c), Im(c), where c is the MAtchete
    coefficient in L = +p*c*O + h.c.  They are NOT RGBeta directions.
    """
    if model not in _supported_models():
        raise CartesianConversionError(f'Unsupported model: {model}')
    same_species_symmetry(record)
    normalized = normalized_record(record, model)
    species = [i for i,n in enumerate(normalized['counts']) for _ in range(n)]
    if record['species'] != [SPECIES[i] for i in species]:
        raise CartesianConversionError('Native species ordering mismatch')
    dims = tuple(normalized['dimensions'])
    expected_dims = tuple((2,*MODEL_DIMS[model[0]])[s//2] for s in species)
    if dims != expected_dims:
        raise CartesianConversionError(f'Native SU2 dimensions mismatch {dims} != {expected_dims}')
    prefactor = exact(record['potential_prefactor'])
    if sp.simplify(prefactor) == 0:
        raise CartesianConversionError('Zero Lagrangian prefactor')
    polynomial = defaultdict(lambda: sp.Integer(0))
    for components in product(*(range(d) for d in dims)):
        cg = normalized['components'][_offset(components,dims)]
        if cg == 0:
            continue
        for monomial, val in _expand_field_product(model,species,components).items():
            polynomial[monomial] += prefactor*cg*val
    responses = []
    n = 4+2*sum(MODEL_DIMS[model[0]])
    for component in ('real','imag'):
        sparse = []
        for monomial, coeff in sorted(polynomial.items()):
            # V = -(c P + conjugate(c P)); when c=a+i b,
            # dV/da = -2*Re(P), dV/db = +2*Im(P).
            v = (-2*sp.re(coeff) if component=='real' else 2*sp.im(coeff))
            v = _real(v)
            if v == 0:
                continue
            multiplicity = sp.Integer(1)
            for i in set(monomial):
                multiplicity *= factorial(monomial.count(i))
            tensor_component = _real(v*multiplicity)
            sparse.append({'indices':list(monomial),
                           'lambda_abcd':_canonical(tensor_component),
                           'monomial_coefficient':_canonical(v)})
        responses.append({'component':component,'entries':sparse})
    return {'symbol':normalized['symbol'],
            'native_species':record['species'],
            'cartesian_dimensions':n,
            'tensor_normalization':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
            'potential_source':'V=-[prefactor*c*O+h.c.]',
            'responses':responses}


def _supported_models() -> frozenset[str]:
    return frozenset(('A_+0','A_-2','A_-4','B_+1','B_-1','B_-3',
                      'C_+1','C_-1','C_-3','D_+0','D_+2','D_-2',
                      'E_+0','E_+2','E_-2','E_-4'))


def convert_matchete_export(payload: Mapping, registry: Mapping) -> dict:
    if (payload.get('format') != 'stage22-exact-tensors-v1' or
        payload.get('basis') != 'Matchete' or
        payload.get('source') != 'MatcheteInvariantTensors'):
        raise CartesianConversionError('Not a native Matchete Stage 22 tensor export')
    expected_models = _supported_models()
    if set(registry['models']) != set(expected_models) or set(payload['models']) != set(expected_models):
        raise CartesianConversionError('Incomplete 16-model source inventory')
    out = {}
    total = 0
    for model in sorted(expected_models):
        records = payload['models'][model].get('tensors')
        expected = registry['models'][model]['total_additional_quartics']
        if not isinstance(records,list) or len(records) != expected:
            raise CartesianConversionError(f'{model}: native quartic count mismatch')
        produced = [convert_record(model, record) for record in records]
        if len({r['symbol'] for r in produced}) != len(produced):
            raise CartesianConversionError(f'{model}: duplicate Matchete coupling symbols')
        out[model] = {'records':produced,'quartic_slots':expected}
        total += expected
    if total != 50:
        raise CartesianConversionError(f'Expected 50 slots, got {total}')
    return {
        'format':'t3-matchete-candidate-cartesian-quartics-v1',
        'certification_status':'UNCERTIFIED: Matchete-only',
        'rgbeta_mapping_certified':False,
        'cartesian_field_assumption':'complex component=(real+i*imag)/sqrt(2)',
        'potential_convention':'V=-L with L=c*O+h.c.',
        'tensor_convention':'V4=lambda_abcd phi_a phi_b phi_c phi_d/4!',
        'models':out,
    }


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--full-flavor":
        sys.exit(full_flavor_main(sys.argv[2:]))
    sys.exit(main())

