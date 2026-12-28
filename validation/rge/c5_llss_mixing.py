"""Independent validation calculations: c5 llss mixing.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from dataclasses import replace
import json
from pathlib import Path
import sympy as sp
from RGE.general.WilsonTensorRGE import calculate_complete_wilson_tensor_rge
from RGE.general.WeinbergTensorAdapter import build_weinberg_wilson_tensor
from RGE.general.WeinbergTensorAdapter import SparseWilsonLookup
from RGE.running.intermediate.ScalarOnlyWilsonTensorRGE import build_scalar_only_rge_context
from RGE.running.intermediate.ScalarOnlyWilsonTensorRGE import calculate_component_betas

# CoupledC5C12SymbolicRGE reference
def canon(key):
    i, j, a, b = key
    return (min(i, j), max(i, j), min(a, b), max(a, b))


def simp(value):
    return sp.factor(sp.simplify(value))


def expr(value):
    return sp.sstr(simp(value))


def canonical_entries(tensor):
    output = {}
    for key, value in tensor.items():
        key = canon(key)
        if key in output and simp(output[key] - value) != 0:
            raise ValueError(f"Inconsistent symmetric components for {key}")
        output[key] = simp(value)
    return {k: v for k, v in output.items() if v != 0}


def matched_components(ctx):
    return canonical_entries(ctx.coefficient.entries)


def evaluate_block(ctx, source, components):
    inputs = replace(ctx.inputs)
    # The Wilson coefficient is supplied independently of the renormalisable
    # inputs, so beta is linear in this source (plus its complex conjugate).
    terms = {}
    for key in components:
        res = calculate_complete_wilson_tensor_rge(
            model=ctx.model, inputs=inputs, output_component=key,
            coefficient=source, simplify_each=False,
        )
        terms[key] = {name: simp(val) for name, val in res.items()}
    return terms


def projection(template, beta, components):
    """Exact reference-component projection with an explicit closure residual.

    The result uses the template's original Matchete normalisation.
    Nonzero residuals mean the one-dimensional subspace is not closed.
    """
    support = [k for k in components if template.get(k, 0) != 0]
    if not support:
        raise ValueError("Projection target has no nonzero components")
    ref = support[0]
    ratio = simp(beta.get(ref, sp.S.Zero) / template[ref])
    residuals = {
        ",".join(map(str, k)): expr(
            beta.get(k, sp.S.Zero) - ratio * template.get(k, sp.S.Zero)
        )
        for k in components
        if simp(beta.get(k, sp.S.Zero) -
                ratio * template.get(k, sp.S.Zero)) != 0
    }
    return {
        "reference_component": list(ref),
        "coefficient": expr(ratio),
        "closed": not residuals,
        "residual_component_count": len(residuals),
        "residuals": residuals,
    }


def compute(wilson_seed, quartic_seed, rgbeta, *, only_mixed=False):
    ctx = build_scalar_only_rge_context(wilson_seed, quartic_seed, rgbeta)
    c12 = matched_components(ctx)
    c5 = canonical_entries(build_weinberg_wilson_tensor(
        ctx.model, ctx.fermion_basis, sp.Integer(1)))
    if set(c12) & set(c5):
        raise ValueError("Weinberg and matched LLSS templates overlap")

    if only_mixed:
        outputs = sorted(set(c12) | set(c5))
    else:
        from RGE.running.intermediate.ScalarOnlyWilsonTensorRGE import (
            closure_output_components,
        )
        outputs = closure_output_components(ctx)

    result = {
        "status": "Success",
        "kind": "symbolic_operator_mixing_blocks",
        "convention": "16*pi^2 dC/dln(mu) = beta[C]",
        "normalisation": (
            "C5 template kappa=1; C12 template is the Matchete PL seed "
            "including its symbolic Yukawa/MF prefactor"
        ),
        "limitations": (
            "The C12 input is a one-generation matched direction, not "
            "an independently normalised complete LLSS operator basis. "
            "Residuals identify non-closure."
        ),
        "metadata": ctx.metadata,
        "input_templates": {
            "C5": {",".join(map(str,k)): expr(v) for k,v in sorted(c5.items())},
            "C12": {",".join(map(str,k)): expr(v) for k,v in sorted(c12.items())},
        },
        "blocks": {},
    }

    targets = {"C5": c5, "C12": c12}
    for source_name, entries in targets.items():
        expanded = {}
        for (i,j,a,b), value in entries.items():
            for key in ((i,j,a,b),(j,i,a,b),(i,j,b,a),(j,i,b,a)):
                expanded[key] = value
        source = SparseWilsonLookup(expanded)
        betas = evaluate_block(ctx, source, outputs)
        serialized = {
            ",".join(map(str,k)): {
                name: expr(value) for name,value in d.items() if value != 0
            }
            for k,d in betas.items() if d["total"] != 0
        }
        result["blocks"][source_name] = {
            "beta_components": serialized,
            "projections": {}
        }
        for target_name, template in targets.items():
            # Project within the target scalar sector, but retain all canonical
            # L/eC components for the complete closure diagnostic.
            region = set(k for k in outputs if k[2] in
                         ({1,2,3,4} if target_name == "C5" else
                          set(range(5,ctx.model.total_real_scalar_dimension+1)))
                         and k[3] in
                         ({1,2,3,4} if target_name == "C5" else
                          set(range(5,ctx.model.total_real_scalar_dimension+1))))
            region |= set(template)
            region = sorted(region)
            totals = {k: betas.get(k,{}).get("total",sp.S.Zero) for k in region}
            result["blocks"][source_name]["projections"][target_name] = (
                projection(template, totals, region))
    return result


def coupledc5c12_symbolicrge_main():
    ap = argparse.ArgumentParser(description='Exact one-loop EFT1 C5 <-> LLSS symbolic mixing.\n\nThis is an independent symbolic block calculation, not the fixed-order\nproduction threshold flow. It reuses the existing WilsonTensorRGE kernel.\n')
    ap.add_argument("wilson_seed", type=Path)
    ap.add_argument("quartic_seed", type=Path)
    ap.add_argument("eft1_rgbeta", type=Path)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--only-mixed", action="store_true",
                    help="Fast check of C5 and matched C12 output supports only")
    args = ap.parse_args()
    data = compute(args.wilson_seed, args.quartic_seed, args.eft1_rgbeta,
                   only_mixed=args.only_mixed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, indent=2)+"\\n", encoding="utf-8")
    print("Saved:",args.output)
    for src, block in data["blocks"].items():
        for tgt, proj in block["projections"].items():
            print(f"{src} -> {tgt}: {proj['coefficient']} "
                  f"closed={proj['closed']} residuals={proj['residual_component_count']}")

# AuditC12C5Mixing reference
def canonical(key: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    i, j, a, b = key
    return min(i, j), max(i, j), min(a, b), max(a, b)


def complete_symmetric_entries(mapping):
    """Canonicalise a separately symmetric fermion/scalar tensor, checking clashes."""
    canonical_values = {}
    for key, raw in mapping.items():
        key = canonical(tuple(key))
        value = sp.simplify(raw)
        if key in canonical_values:
            if sp.simplify(canonical_values[key] - value) != 0:
                raise ValueError(f"Tensor symmetry conflict at {key}")
        else:
            canonical_values[key] = value
    full = {}
    for (i, j, a, b), v in canonical_values.items():
        if v == 0:
            continue
        for key in ((i, j, a, b), (j, i, a, b),
                    (i, j, b, a), (j, i, b, a)):
            full[key] = v
    return full


def mixed_yukawa_part(expr):
    """Remove terms surviving when either y1 or y2 is set to zero."""
    y1, y2 = sp.symbols("y1 y2")
    e = sp.expand(expr)
    zero1 = {y1: 0, sp.conjugate(y1): 0}
    zero2 = {y2: 0, sp.conjugate(y2): 0}
    return sp.simplify(
        e - e.subs(zero1) - e.subs(zero2) + e.subs({**zero1, **zero2})
    )


def make_seeds(context):
    raw = getattr(context.coefficient, "entries", None)
    if raw is None:
        raise TypeError("Expected Matchete-derived sparse Wilson entries")
    mixed = {
        k: v
        for k, original in raw.items()
        if (v := mixed_yukawa_part(original)) != 0
    }
    c12 = complete_symmetric_entries(mixed)
    kappa = sp.Symbol("kappa")
    c5 = complete_symmetric_entries(
        build_weinberg_wilson_tensor(
            context.model, context.fermion_basis, kappa
        )
    )
    if not c12:
        raise ValueError("No mixed y1-y2 LLSS tensor components found")
    if not c5:
        raise ValueError("No embedded Weinberg tensor components found")
    return c12, c5


def operator_components(context):
    fb = context.fermion_basis
    l = (fb.global_index("L", 1), fb.global_index("L", 2))
    h = set(context.model.block("H").indices)
    scalars = range(1, context.model.total_real_scalar_dimension + 1)
    c5 = []
    llss = []
    other = []
    for i in l:
        for j in l:
            if j < i:
                continue
            for a in scalars:
                for b in range(a, context.model.total_real_scalar_dimension + 1):
                    key = (i, j, a, b)
                    if a in h and b in h:
                        c5.append(key)
                    elif a not in h and b not in h:
                        llss.append(key)
                    else:
                        other.append(key)
    return {"C5_HH": c5, "LLSS": llss, "mixed_HS": other}


def seed_projection_report(source, target, beta_map, target_keys):
    """Compute component-level projection, plus failures of exact proportionality.

    For the LLSS class, a single C12 basis tensor need not span every allowed
    invariant. We report that distinction rather than discarding residuals.
    """
    generated = {
        ",".join(map(str, k)): sp.sstr(sp.factor(sp.simplify(
            beta_map.get(k, {}).get("total", 0)
        )))
        for k in target_keys
        if sp.simplify(beta_map.get(k, {}).get("total", 0)) != 0
    }
    reference = [k for k in target_keys
                 if sp.simplify(target.get(k, 0)) != 0]
    ratio = None
    residuals = {}
    if reference:
        pivot = reference[0]
        b = sp.simplify(beta_map.get(pivot, {}).get("total", 0))
        ratio = sp.simplify(b / target[pivot])
        for k in target_keys:
            value = sp.simplify(beta_map.get(k, {}).get("total", 0))
            expected = ratio * target.get(k, 0)
            residual = sp.simplify(value - expected)
            if residual != 0:
                residuals[",".join(map(str,k))] = sp.sstr(residual)
    return {
        "source": source,
        "nonzero_target_components": len(generated),
        "generated_components": generated,
        "reference_tensor_component_count": len(reference),
        "proportionality_factor": sp.sstr(ratio) if ratio is not None else None,
        "proportionality_residual_count": len(residuals),
        "proportionality_residuals": residuals,
    }


def audit(context):
    c12, c5 = make_seeds(context)
    groups = operator_components(context)
    results = {}
    for label, seed in (("C12_only", c12), ("C5_only", c5)):
        specialised = replace(context, coefficient=SparseWilsonLookup(seed))
        # Restrict output to external LL channels. No automatic restriction to
        # initially nonzero support: this catches cross-operator generation.
        from RGE.general.WilsonTensorRGE import calculate_complete_wilson_tensor_rge
        betas = {}
        for keys in groups.values():
            for key in keys:
                contributions = calculate_complete_wilson_tensor_rge(
                    model=specialised.model, inputs=specialised.inputs,
                    output_component=key, coefficient=specialised.coefficient,
                    simplify_each=False,
                )
                if sp.simplify(contributions["total"]) != 0:
                    betas[key] = contributions
        results[label] = {}
        for name, keys in groups.items():
            template = c5 if name == "C5_HH" else c12 if name == "LLSS" else {}
            results[label][name] = seed_projection_report(
                label, template, betas, keys
            )
    return {
        "status": "AuditComplete",
        "scope": "one-generation component-level audit, not a full-flavor RGE",
        "c12_seed_components": len(c12),
        "c5_seed_components": len(c5),
        "mixing": results,
        "warning": ("An LLSS component need not lie in the one-dimensional C12 "
                    "subspace. Check proportionality residuals before interpreting "
                    "the entries as a closed 2x2 anomalous-dimension matrix."),
    }


def auditc12c5_mixing_main():
    parser = argparse.ArgumentParser(description='Independent two-seed audit of dimension-five operator mixing in scalar T3 EFT.\n\nDiagnostic only: never changes production matching, RGEs, or numerical results.\n\nUsage:\n python -m validation.rge.c5_llss_mixing AuditC12C5Mixing --data-dir PATH\n\nThe context is the existing *one-generation* symbolic representation. The C12\nseed is the mixed-y1-y2 part of the Matchete-derived LLSS tensor, while the C5\nseed is an independent Weinberg operator embedded in the same real-scalar basis.\nA nonzero cross block means the corresponding source generates a component of\nthe other operator class; it does NOT establish a complete closed 2x2 EFT basis.\n')
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="Directory containing eft1_after_F_*_seed.json and eft1_rgbeta_rge.json")
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()
    d = args.data_dir
    context = build_scalar_only_rge_context(
        d / "eft1_after_F_wilson_seed.json",
        d / "eft1_after_F_scalar_quartic_seed.json",
        d / "eft1_rgbeta_rge.json",
    )
    result = audit(context)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "c12_seed_components": result["c12_seed_components"],
        "c5_seed_components": result["c5_seed_components"],
        "counts": {s: {t: v["nonzero_target_components"]
                      for t, v in targets.items()}
                   for s, targets in result["mixing"].items()},
        "proportionality_residual_counts": {
            s: {t: v["proportionality_residual_count"]
                for t, v in targets.items()}
            for s, targets in result["mixing"].items()},
        "full_output": str(args.output) if args.output else "not saved",
    }, indent=2))

# ValidateC12C5Mixing reference
KAPPA = sp.Symbol("kappa")
Y1, Y2, MF = sp.symbols("y1 y2 MF")
S = sp.conjugate(Y1) * sp.conjugate(Y2) / MF
LAM_T3 = sp.Symbol("lambdaT3")

def parse(raw):
    return sp.sympify(str(raw), locals={"conjugate": sp.conjugate, "I": sp.I,
                                      "sqrt": sp.sqrt, "kappa": KAPPA})

def equal(a, b):
    return sp.simplify(a - b) == 0

def ratio(audit, source, target):
    return parse(audit["mixing"][source][target]["proportionality_factor"])

def extract_matrix(audit):
    block = audit.get("mixing", {})
    for source in ("C12_only", "C5_only"):
        for target in ("LLSS", "C5_HH", "mixed_HS"):
            item = block[source][target]
            if item["proportionality_residual_count"] != 0:
                raise ValueError(f"Non-closed operator direction {source}->{target}: "
                                 f"{item['proportionality_residual_count']} residuals")
            if target == "mixed_HS" and item["nonzero_target_components"]:
                raise ValueError(f"Additional mixed H/S operators generated by {source}")
    # The ratio for C12_only -> C5_HH is beta_kappa/kappa,
    # and for C5_only -> LLSS is beta_s/s.
    g1212 = ratio(audit, "C12_only", "LLSS")
    g5512 = sp.cancel(ratio(audit, "C12_only", "C5_HH") * KAPPA / S)
    g125 = sp.cancel(ratio(audit, "C5_only", "LLSS") * S / KAPPA)
    g55 = ratio(audit, "C5_only", "C5_HH")
    forbidden = {KAPPA, Y1, Y2, MF}
    for name, value in {"g1212": g1212, "g125": g125,
                        "g5512": g5512, "g55": g55}.items():
        if any(value.has(v, sp.conjugate(v)) for v in forbidden):
            raise ValueError(f"{name} still depends on Wilson seed parameters: {value}")
    return {"gamma_12_12": sp.simplify(g1212),
            "gamma_12_5": sp.simplify(g125),
            "gamma_5_12": sp.simplify(g5512),
            "gamma_5_5": sp.simplify(g55)}

def validate(audit, production=None):
    mat = extract_matrix(audit)
    checks = {}
    checks["forward_lambdaT3"] = equal(
        mat["gamma_5_12"], 4*sp.sqrt(3)*LAM_T3/3)
    checks["reverse_conjugate_lambdaT3"] = equal(
        mat["gamma_12_5"], 8*sp.sqrt(3)*sp.conjugate(LAM_T3)/3)
    checks["offdiagonal_factor_two"] = equal(
        mat["gamma_12_5"], 2*sp.conjugate(mat["gamma_5_12"]))
    checks["both_offdiagonal_nonzero"] = (
        mat["gamma_12_5"] != 0 and mat["gamma_5_12"] != 0
    )
    checks["all_audit_proportionality_residuals_zero"] = all(
        audit["mixing"][src][tgt]["proportionality_residual_count"] == 0
        for src in ("C12_only", "C5_only")
        for tgt in ("C5_HH", "LLSS", "mixed_HS")
    )
    checks["no_mixed_HS_outputs"] = all(
        audit["mixing"][src]["mixed_HS"]["nonzero_target_components"] == 0
        for src in ("C12_only", "C5_only")
    )
    prod_details = {"status": "not_provided"}
    if production is not None:
        diagnostic = production.get("weinberg_subspace_validation") or {}
        if "beta_kappa_16pi2" not in diagnostic:
            raise ValueError("Production JSON lacks Weinberg beta diagnostic")
        production_beta = parse(diagnostic["beta_kappa_16pi2"])
        audit_beta = sp.simplify(mat["gamma_5_12"] * S)
        checks["production_forward_matches_audit"] = equal(
            production_beta, audit_beta
        )
        prod_details = {
            "status": "checked",
            "production_beta_kappa": sp.sstr(production_beta),
            "audit_beta_kappa": sp.sstr(audit_beta),
        }
    # The adapter creates quartic symbols from Matchete's coupling names.
    # No claim about their numerical mapping is made by this tool.
    scalar_symbol_names = sorted({
        symbol.name for name in ("gamma_12_12", "gamma_12_5",
                                "gamma_5_12", "gamma_5_5")
        for symbol in mat[name].free_symbols
    })
    unresolved_higgs_quartic = "λ" in scalar_symbol_names
    return {
        "status": "ChecksPassed" if all(checks.values()) else "ChecksFailed",
        "scope": "one-generation algebraic/source consistency only",
        "anomalous_dimension_matrix": {
            name: sp.sstr(value) for name, value in mat.items()
        },
        "checks": checks,
        "production_comparison": prod_details,
        "scalar_symbols": scalar_symbol_names,
        "higgs_quartic_mapping": {
            "status": "requires_explicit_mapping" if unresolved_higgs_quartic
                      else "no_unicode_lambda_detected",
            "note": ("The quartic tensor adapter uses original Matchete coupling "
                     "names. Do not identify λ with lambdaH without checking "
                     "the model/exported seed and numerical RGBeta dictionary.")
        },
        "independent_physics_normalization_verified": False,
        "full_flavor_closure_verified": False,
    }

def validatec12c5_mixing_main():
    parser = argparse.ArgumentParser(description='Validate the one-generation C12/C5 symbolic mixing audit.\n\nUses the two-seed audit JSON as input. Extracts the four anomalous-dimension\nblocks in canonical coordinates:\n    C12 = (conjugate(y1)*conjugate(y2)/MF) * T12\n    C5 = kappa * T5\nand optionally compares the direct C12->C5 beta with the production\neft1_wilson_rge.json Weinberg diagnostic.\n\nThis tests internal algebra and existing production consistency, NOT an\nindependent field-theoretic derivation of the master anomalous dimension.\n')
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--production-rge", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    audit = json.loads(args.audit.read_text(encoding="utf-8"))
    production = (json.loads(args.production_rge.read_text(encoding="utf-8"))
                  if args.production_rge else None)
    result = validate(audit, production)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["status"] == "ChecksPassed" else 1)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CoupledC5C12SymbolicRGE', 'AuditC12C5Mixing', 'ValidateC12C5Mixing')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.rge.c5_llss_mixing <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CoupledC5C12SymbolicRGE':
        coupledc5c12_symbolicrge_main()
    elif check == 'AuditC12C5Mixing':
        auditc12c5_mixing_main()
    elif check == 'ValidateC12C5Mixing':
        validatec12c5_mixing_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
