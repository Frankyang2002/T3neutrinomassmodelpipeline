"""Independent validation calculations: charge inventory.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import itertools
import json
from pathlib import Path
import sympy as sp
from RGE.running.intermediate.IntermediateMatcheteParsing import load_cg_registry
from fractions import Fraction
from typing import Any

# AuditT3ComponentMultiplicity reference
NAMES = ("T3Y1CG", "T3Y2CG", "T3MixCG")


def expand_tensor(tensor: sp.MutableDenseNDimArray, dimensions: tuple[int, ...]):
    """Restore singleton axes omitted from Matchete's sparse CG representation."""
    kept = tuple(i for i, d in enumerate(dimensions) if d > 1)
    shape = tuple(int(v) for v in tensor.shape)
    expected = tuple(dimensions[i] for i in kept)
    if shape != expected:
        raise ValueError(f"CG axes {shape} do not agree with expected {expected}")
    for indices in itertools.product(*(range(1, d + 1) for d in dimensions)):
        active = tuple(indices[i] - 1 for i in kept)
        weight = sp.simplify(tensor[active])
        if weight != 0:
            yield indices, weight


def audit_registry(path: Path) -> dict:
    payload = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if payload.get("status") != "Success":
        raise ValueError(f"Incomplete CG export: {path}")
    meta = payload["metadata"]
    d1, d2, df = (int(meta[k]) for k in ("dS1", "dS2", "dF"))
    dimensions = {
        "T3Y1CG": (2, df, d1),
        "T3Y2CG": (2, df, d2),
        "T3MixCG": (2, 2, d1, d2),
    }
    registry = load_cg_registry(payload)
    if any(k not in registry for k in NAMES):
        raise ValueError(f"Missing CG tensors: {sorted(set(NAMES) - set(registry))}")
    vertices = {}
    for name in NAMES:
        dims = dimensions[name]
        rows = [
            {"indices": list(indices), "cg": str(weight),
             "cg_abs_squared": str(sp.simplify(weight * sp.conjugate(weight)))}
            for indices, weight in expand_tensor(registry[name].tensor, dims)
        ]
        vertices[name] = {
            "dimensions": list(dims),
            "nonzero_component_count": len(rows),
            "sum_cg_abs_squared": str(sp.simplify(sum(
                (sp.sympify(row["cg_abs_squared"]) for row in rows), sp.S.Zero
            ))),
            "components": rows,
        }
    return {
        "source": str(path),
        "model": {k: meta[k] for k in ("dS1", "dS2", "dF", "alpha")},
        "vertices": vertices,
        "loop_multiplicity": None,
        "compensation_factor": None,
        "status": "component_support_only",
        "warning": ("Nonzero CG entries include charged states, different weights, "
                    "and field conjugation. Their count is NOT the count of "
                    "equivalent neutrino-mass loop contributions. The full "
                    "charge-selected topology contraction is still required."),
    }


def auditt3_component_multiplicity_main() -> int:
    parser = argparse.ArgumentParser(description='Audit exact UV T3 CG component support; do not infer loop multiplicity.\n\nUses Matchete-exported T3Y1CG, T3Y2CG, T3MixCG. This is a prerequisite\nfor computing charge-compatible loop contractions, not itself an integer\nmultiplicity or a prescription for rescaling lambdaT3.\n')
    parser.add_argument("--root", type=Path, default=Path("output/full/hypercharge"))
    parser.add_argument("--output", type=Path, default=Path("Reports/output/full/multiplicity/component_support_audit.json"))
    args = parser.parse_args()
    paths = sorted(args.root.rglob("uv_cg_registry.json"))
    if not paths:
        print("No uv_cg_registry.json found. Export the UV CG tensors first; no counts were invented.")
        return 2
    cases, errors = [], []
    for path in paths:
        try:
            cases.append(audit_registry(path))
        except (ValueError, KeyError, TypeError, IndexError) as exc:
            errors.append({"path": str(path), "error": str(exc)})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"cases": cases, "errors": errors}, indent=2), encoding="utf-8")
    print(f"Component CG audits: {len(cases)}; failures: {len(errors)}")
    print(f"Report: {args.output}")
    print("No multiplicity correction has been assigned or applied.")
    return 1 if errors else 0

# AuditT3ChargeSpectrum reference
DEFAULT_INPUT = Path('Reports/output/full/multiplicity/component_support_audit.json')
DEFAULT_OUTPUT = Path('Reports/output/full/multiplicity/charge_spectrum_audit.json')


def _fmt(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f'{x.numerator}/{x.denominator}'


def charge_spectrum(dimension: int, hypercharge: Fraction) -> list[dict]:
    """List abstract isospin weights m=j,...,-j and Q=m+Y."""
    if not isinstance(dimension, int) or dimension < 1:
        raise ValueError('SU(2) dimension must be a positive integer')
    j = Fraction(dimension - 1, 2)
    return [{'m': _fmt(j - k), 'Q': _fmt(j - k + hypercharge)}
            for k in range(dimension)]


def audit_case(case: dict) -> dict:
    m = case['model']
    d1, d2, df, alpha = (int(m[k]) for k in ('dS1', 'dS2', 'dF', 'alpha'))
    y = {'S1': Fraction(alpha, 2), 'S2': Fraction(alpha + 2, 2),
         'F': Fraction(alpha + 1, 2), 'L': Fraction(-1, 2), 'H': Fraction(1, 2)}
    dimensions = {'S1': d1, 'S2': d2, 'F': df, 'L': 2, 'H': 2}
    fields = {
        name: {'dimension': dimensions[name], 'hypercharge': _fmt(y[name]),
               'weights_and_charges': charge_spectrum(dimensions[name], y[name]),
               'conjugate_charges': [_fmt(-Fraction(x['Q']))
                                     for x in charge_spectrum(dimensions[name], y[name])]}
        for name in ('L', 'H', 'F', 'S1', 'S2')
    }
    return {'model': m, 'fields': fields,
            'neutral_components': {name: [v['m'] for v in item['weights_and_charges'] if v['Q'] == '0']
                                   for name, item in fields.items()},
            'input_tensor_nonzero_entries': {name: int(v['nonzero_component_count'])
                                            for name, v in case['vertices'].items()},
            'physical_charge_basis_contraction': 'not_computed',
            'verified_loop_multiplicity': None,
            'compensation_factor': None}


def auditt3_charge_spectrum_audit(payload: dict) -> dict:
    cases = payload.get('cases')
    if not isinstance(cases, list) or not cases:
        raise ValueError('Input must contain nonempty cases array')
    models = [audit_case(case) for case in cases]
    keys = [(p['model']['dS1'], p['model']['dS2'], p['model']['dF'], p['model']['alpha'])
            for p in models]
    if len(set(keys)) != len(keys):
        raise ValueError('Duplicated T3 model in input')
    return {'status': 'charge_spectra_verified_component_basis_unresolved',
            'count': len(models), 'models': models,
            'convention': 'Q = T3 + Y; SU(2) abstract weights j,j-1,...,-j; conjugates have opposite charges',
            'warning': ('These are spectra, not CG-array component labels. Matchete triplet indices may be '
                        'in a real Cartesian basis. Without the exact generator and basis rotation, '
                        'the neutrino loop cannot be charge-selected from CG array positions; '
                        'no multiplicity factor is assigned.')}


def auditt3_charge_spectrum_main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description='Exact electric-charge spectra for T3 models; no unverified CG basis mapping.\n\nInput: component_support_audit.json from AuditT3ComponentMultiplicity.\nOutput: per-model SU(2) weight/charge spectra and a basis-mapping warning.\n\nThe Matchete d=3 CG array index is *not* asserted to equal ordered T3.\nThe spectra do NOT assign physical neutrino-mass multiplicities.\n')
    p.add_argument('--input', type=Path, default=DEFAULT_INPUT)
    p.add_argument('--output', type=Path, default=DEFAULT_OUTPUT)
    args = p.parse_args(argv)
    if not args.input.is_file():
        p.error(f'Input not found: {args.input} (use --input to specify location)')
    result = auditt3_charge_spectrum_audit(json.loads(args.input.read_text(encoding='utf-8-sig')))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(f'Charge spectra: {result["count"]} models; multiplicities assigned: 0')
    print('Triplet CG basis mapping: unresolved; no scalar coupling changed')
    print(f'JSON: {args.output.resolve()}')
    return 0

# AuditT3ChargeChannels reference
def _parse_charge(value: str) -> Fraction:
    return Fraction(str(value))


def charge_channels(case: dict[str, Any]) -> dict[str, Any]:
    fields = case["fields"]
    charges = {
        name: {_parse_charge(x["Q"]) for x in fields[name]["weights_and_charges"]}
        for name in ("F", "S1", "S2")
    }
    common = sorted(charges["F"] & charges["S1"] & charges["S2"])
    return {
        "model": case["model"],
        "internal_charge_channels": [str(c) for c in common],
        "charge_allowed_channel_count": len(common),
        "cg_contraction_verified": False,
        "equal_channel_weights_verified": False,
        "verified_loop_multiplicity": None,
        "compensation_factor": None,
    }


def auditt3_charge_channels_audit(payload: dict[str, Any]) -> dict[str, Any]:
    cases = payload.get("models", [])
    if not cases:
        raise ValueError("Charge-spectrum input contains no models")
    rows = [charge_channels(case) for case in cases]
    return {
        "status": "charge_allowed_channels_only",
        "count": len(rows),
        "selection_rule": "Q(F)=Q(S1)=Q(S2) for external neutrinos and neutral Higgs",
        "models": rows,
        "warning": "Charge matching is necessary, not sufficient. Do not set lambdaT3 compensation factors until transformed CG weights and propagator contractions are verified.",
    }


def auditt3_charge_channels_main() -> None:
    parser = argparse.ArgumentParser(description='Charge-conservation-only audit of T3 neutrino-mass internal channels.\n\nThe UV interactions are bar(L) F^c S1, bar(L) F S2^dagger,\nand H H S1 S2^dagger. For neutral external legs all three\ninternal particle charges must agree: QF=QS1=QS2.\n\nThese charge intersections are NECESSARY conditions, not a verification\nof nonzero CG coefficients, equal loop weights, or multiplicity factors.\n')
    parser.add_argument("--input", type=Path,
                        default=Path("Reports/output/full/multiplicity/charge_spectrum_audit.json"))
    parser.add_argument("--output", type=Path,
                        default=Path("Reports/output/full/multiplicity/charge_channels.json"))
    args = parser.parse_args()
    result = auditt3_charge_channels_audit(json.loads(args.input.read_text(encoding="utf-8-sig")))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Models: {result['count']}")
    for row in result["models"]:
        m = row["model"]
        print(f"  ({m['dS1']},{m['dS2']},{m['dF']}), alpha={m['alpha']}: "
              f"charges={row['internal_charge_channels']}; "
              f"charge-allowed channels={row['charge_allowed_channel_count']}")
    print(f"JSON: {args.output}")
    print("Physical loop multiplicity: not yet verified")


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('AuditT3ComponentMultiplicity', 'AuditT3ChargeSpectrum', 'AuditT3ChargeChannels')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.direct_one_loop.charge_inventory <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'AuditT3ComponentMultiplicity':
        raise SystemExit(auditt3_component_multiplicity_main())
    elif check == 'AuditT3ChargeSpectrum':
        raise SystemExit(auditt3_charge_spectrum_main())
    elif check == 'AuditT3ChargeChannels':
        auditt3_charge_channels_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
