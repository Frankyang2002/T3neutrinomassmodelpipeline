"""General T3 F-threshold Wilson *flavour-factor* handoff, all 16 models.

Uses the actual Matchete tree-EFT operator strings. For each nonmixed model,
replaces its two source Yukawa factors and one heavy mass denominator by ONE,
retaining all scalar fields, CGs, signs, phases and symmetry prefactors in the
original operator template. The corresponding ordered 3x3 flavour matrix is
computed from the evolved UV state at mu_F in the existing heavy mass basis:

    W[p,q] = sum_r Y_A[p,r]^(bar?) Y_B[q,r]^(bar?) / M_F[r].

Thus a source term is represented as operator_template * W[p,q]. This is
an *operator-level factorisation*, not a canonical real C_ijab tensor.
The tree source needs its own exact SU(2)/scalar mass-basis map before the
existing scalar-only Wilson master RGE can be applied to every model.

B_-1/C_-1 preserve their independently matched X/Y operator source but do
NOT import numerical masses/couplings from an unrelated mixed mass basis.
Neither low-energy C5 nor full sequential EFT is computed here.

From repo root:
 python -X utf8 -m validation.rge.wilson.RunT3GeneralWilsonBoundary --all
 python -X utf8 -m validation.rge.wilson.RunT3GeneralWilsonBoundary --model A_-2
"""
from __future__ import annotations
import sys as _v59_sys

if __name__ == "__main__" and not __package__:
    import sys as _t3_cli_sys
    from pathlib import Path as _t3_cli_path
    _t3_cli_sys.path.insert(0, str(_t3_cli_path(__file__).resolve().parents[3]))
    _t3_cli_sys.dont_write_bytecode = True


import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import re
from types import SimpleNamespace
from typing import Any, Mapping

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
MODELS = tuple(f"{f}_{n:+d}" for f, nums in {
    "A": (-4, -2, 0), "B": (-3, -1, 1), "C": (-3, -1, 1),
    "D": (-2, 0, 2), "E": (-4, -2, 0, 2),
}.items() for n in nums)
MIXED = frozenset(("B_-1", "C_-1"))
DEFAULT_F_ROOTS = (
    Path("output/general_observable/fermion_first_self_fix_v2"),
    Path("output/general_observable/fermion_first_all16_v1"),
)
DEFAULT_R_ROOTS = (
    Path("output/general_observable/mixed_adapter_v3"),
    Path("output/general_observable/vectorlike_fix_v2"),
    Path("output/general_observable/all16_v1"),
)
DEFAULT_OUT = Path("output/general_observable/general_wilson_boundary_v1")
FORMAT = "t3-source-exact-F-tree-flavour-operator-handoff-v1"
# Require explicit 3x3 flavour factors and shared internal heavy index.
_YUK = re.compile(
    r"(?P<bar>Bar\[)?Coupling\[(?P<name>y1Conj|y2Conj|y1|y2),\s*"
    r"\{Index\[(?P<external>[^\],]+),\s*Flavor\],\s*"
    r"Index\[(?P<internal>[^\],]+),\s*NFlavor\]\},\s*0\]"
    r"(?P<close>\])?"
)
_MF = re.compile(
    r"(?P<bar>Bar\[)?Coupling\[MF,\s*(?:\{\}|\{Index\[(?P<internal>[^\],]+),\s*NFlavor\]\}),\s*0\]"
    r"(?P<close>\])?"
)


def tag(model: str) -> str:
    return model.replace("+", "p").replace("-", "m")


def read(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(value, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return value


def save(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def decode(value: Any) -> Any:
    if isinstance(value, dict) and set(value) == {"real", "imag"}:
        return complex(float(value["real"]), float(value["imag"]))
    if isinstance(value, list):
        return [decode(x) for x in value]
    return value


def encode_matrix(value: np.ndarray) -> dict:
    m = np.asarray(value, dtype=complex)
    if m.shape != (3, 3) or not np.isfinite(m).all():
        raise ValueError("Expected finite 3x3 complex matrix")
    return {"real": m.real.tolist(), "imag": m.imag.tolist(),
            "frobenius_norm": float(np.linalg.norm(m))}


@dataclass(frozen=True)
class FlavorFactor:
    name: str
    conjugated: bool
    external_index: str
    heavy_index: str
    span: tuple[int, int]


def _factors(text: str) -> list[FlavorFactor]:
    out = []
    for match in _YUK.finditer(text):
        barred = match.group("bar") is not None
        if barred != (match.group("close") is not None):
            raise ValueError("Unbalanced Bar wrapper on Yukawa factor")
        out.append(FlavorFactor(match.group("name"), barred,
                                match.group("external"), match.group("internal"),
                                match.span()))
    return out


def _normalise_term(text: str) -> dict:
    """Extract only algebraically exact factorizations; fail closed otherwise."""
    if not isinstance(text, str) or not text.strip():
        raise ValueError("Empty matched Wilson term")
    if "GammaCC" not in text or "Field[NewFermion" in text:
        raise ValueError("Not a first-threshold light-field Majorana Wilson term")
    factors = _factors(text)
    if len(factors) != 2:
        raise ValueError(f"Expected exactly two source Yukawa factors, found {len(factors)}")
    if len(set(f.heavy_index for f in factors)) != 1:
        raise ValueError("No common heavy-flavour Yukawa dummy")
    if len(set(f.external_index for f in factors)) != 2:
        raise ValueError("Expected two distinct external lepton flavour dummies")
    mf = list(_MF.finditer(text))
    if len(mf) != 1:
        raise ValueError(f"Expected exactly one MF symbol, got {len(mf)}")
    mass = mf[0]
    if (mass.group("bar") is not None) != (mass.group("close") is not None):
        raise ValueError("Unbalanced Bar wrapper on MF")
    if mass.group("internal") is not None and mass.group("internal") != factors[0].heavy_index:
        raise ValueError("Heavy mass and Yukawas use distinct NFlavor indices")
    # MF must occur once in the denominator. Matchete's E-family source
    # contains an exact /(Sqrt[3]*MF), whereas most families use /MF.
    # Retain the Sqrt[3] factor in the symbolic operator template.
    prefix = text[:mass.start()].rstrip()
    if prefix.endswith("/"):
        pass
    elif prefix.endswith("*"):
        scale_product = re.search(r"/\(\s*(?:Sqrt\[\d+\]|\d+(?:/\d+)?)\s*\*\s*$", prefix)
        if not scale_product or not text[mass.end():].lstrip().startswith(")"):
            raise ValueError("MF embedded in unverified mass-denominator product")
    else:
        raise ValueError("MF not in a recognizable inverse-mass tree factor")
    if len(re.findall(r"Coupling\[(?:y1Conj|y2Conj|y1|y2|MF)\b", text)) != 3:
        raise ValueError("Unrecognized additional Yukawa/heavy mass insertion")
    spans = [(f.span[0], f.span[1]) for f in factors] + [mass.span()]
    spans.sort()
    if any(a[1] > b[0] for a, b in zip(spans, spans[1:])):
        raise ValueError("Overlapping flavor-factor spans")
    template = text
    for start, stop in reversed(spans):
        template = template[:start] + "1" + template[stop:]
    if "Coupling[MF" in template or re.search(r"Coupling\[y(?:1|2)", template):
        raise ValueError("Unreplaced threshold flavor symbols")
    return {
        "source_term_inputform": text,
        "operator_template_unit_flavor_inputform": template,
        "factors": [dict(name=f.name, conjugated=f.conjugated,
                         external_index=f.external_index,
                         heavy_index=f.heavy_index) for f in factors],
        "heavy_mass_power": -1,
        "symmetric_flavour_combination_assumed": False,
    }


def _validate_seed(seed: dict, model: str) -> list[dict]:
    if seed.get("IntegratedFields") != ["F"] or seed.get("ActiveHeavyFields") != ["S1", "S2"]:
        raise ValueError(f"{model}: not an F-only Matchete seed")
    terms = seed.get("TreeWilsonTerms")
    if not isinstance(terms, list) or seed.get("TreeWilsonTermCount") != len(terms) or not terms:
        raise ValueError(f"{model}: invalid tree Wilson inventory")
    selected = [x for x in terms if x.get("Chirality") == "PL"]
    if not selected:
        raise ValueError(f"{model}: no physical PL threshold Wilson sector")
    result = []
    for term in selected:
        factorisation = _normalise_term(term["TermInputForm"])
        factorisation["source_index"] = int(term["Index"])
        factorisation["cg_names"] = term.get("CGNames", [])
        result.append(factorisation)
    return result


def flavour_matrix(row: Mapping, masses: np.ndarray,
                   yukawas: Mapping[str, np.ndarray]) -> np.ndarray:
    """Numerically lift the source's ORDERED Yukawa product; no ad hoc 1/2."""
    fs = row["factors"]
    m = np.asarray(masses, dtype=float)
    if m.shape != (3,) or not np.isfinite(m).all() or np.any(m <= 0):
        raise ValueError("Invalid positive heavy-mass eigenvalues")
    a = np.asarray(yukawas[fs[0]["name"]], dtype=complex)
    b = np.asarray(yukawas[fs[1]["name"]], dtype=complex)
    if a.shape != (3, 3) or b.shape != (3, 3) or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Yukawa must be finite 3x3 complex")
    if fs[0]["conjugated"]:
        a = a.conj()
    if fs[1]["conjugated"]:
        b = b.conj()
    return (a / m[None, :]) @ b.T


def _root_paths(text: str | None, defaults: tuple[Path, ...]) -> tuple[Path, ...]:
    return tuple(Path(x.strip()) for x in text.split(",") if x.strip()) if text else defaults


def _find_model_file(model: str, roots: tuple[Path, ...], tail: str) -> Path:
    found = [ROOT / p / tag(model) / tail for p in roots]
    existing = [p for p in found if p.is_file()]
    if not existing:
        raise FileNotFoundError(f"No {tail} for {model}; searched: {found}")
    return existing[0]


def _running_basis(model: str, running_path: Path, required: set[str]):
    from validation.matching.NativeCoefficients import prepare_heavy_flavour
    data = read(running_path)
    if data.get("model") != model or data.get("status") != "NumericalRenormalisableRunningOnly":
        raise ValueError(f"{model}: invalid numerical UV/EFT1 output")
    state = data["uv_at_fermion_threshold"]
    required = set(required) | {"y1", "y2"}
    if not required <= set(state):
        raise ValueError(f"{model}: missing evolved Yukawas {sorted(required - set(state))}")
    uv = SimpleNamespace(
        MF=np.asarray(decode(state["MF"]), dtype=complex),
        y1=np.asarray(decode(state["y1"]), dtype=complex),
        y2=np.asarray(decode(state["y2"]), dtype=complex),
        general_couplings={k: np.asarray(decode(state[k]), dtype=complex)
                           for k in required - {"y1", "y2"}},
        representation=SimpleNamespace(majorana_fermion=model.endswith("_-1")),
    )
    masses, yukawas, diagnostics = prepare_heavy_flavour(uv, required)
    return data, masses, yukawas, diagnostics


def _first_threshold(model: str, roots: tuple[Path, ...]) -> tuple[dict, Path, Path]:
    folder_status = _find_model_file(model, roots, "status.json")
    status = read(folder_status)
    if status.get("model") != model:
        raise ValueError(f"Wrong model in {folder_status}")
    if model in MIXED:
        if status.get("status") != "FermionThresholdMixedMassTreeLLSSExported":
            raise ValueError("Mixed model lacks Matchete X/Y tree certificate")
        raw = Path(status["llss_operator_file"])
        if not raw.is_absolute():
            raw = ROOT / raw
        if not raw.is_file():
            raise FileNotFoundError(f"Missing mixed-mass Matchete LLSS source {raw}")
        return status, raw, folder_status
    if status.get("status") != "FermionThresholdTreeWilsonExported":
        raise ValueError(f"{model}: first-threshold tree matching did not succeed")
    folder = folder_status.parent
    sources = list((folder / "data").glob("*wilson_seed.json"))
    if len(sources) != 1:
        raise ValueError(f"{model}: expected exactly one Wilson seed JSON")
    return status, sources[0], folder_status


def process(model: str, f_roots: tuple[Path, ...], r_roots: tuple[Path, ...],
            output: Path) -> dict:
    f, source, certificate = _first_threshold(model, f_roots)
    target = output / tag(model) / "wilson_boundary.json"
    source_info = dict(first_threshold_certificate=str(certificate),
                       first_threshold_sha256=digest(certificate),
                       matchete_operator_source=str(source),
                       matchete_operator_sha256=digest(source))
    if model in MIXED:
        report = {
            "format": FORMAT, "model": model,
            "status": "VerifiedMixedMassFThresholdSource_NumericalFlavourBoundaryNotConnected",
            "source": source_info,
            "operator_term_count": f["tree_wilson_term_count"],
            "mixed_scalar_mass_basis": f.get("mass_basis"),
            "reason": "X/Y source is from the separate prepared mixed-mass basis; current benchmark U(mu_S) not mapped to that Matchete source",
            "numerical_wilson_boundary_computed": False,
            "canonical_real_wilson_tensor_computed": False,
            "eft1_wilson_rge_computed": False,
            "sequential_c5_computed": False,
        }
        save(target, report)
        return {"model": model, "status": report["status"],
                "operator_count": report["operator_term_count"], "output": str(target)}
    seed = read(source)
    rows = _validate_seed(seed, model)
    running_path = _find_model_file(model, r_roots, "running.json")
    required = {f["name"] for row in rows for f in row["factors"]}
    running, masses, ys, basis_diag = _running_basis(model, running_path, required)
    for row in rows:
        row["flavour_matrix_axes_external_indices"] = [f["external_index"] for f in row["factors"]]
        row["ordered_flavour_matrix_gev_inv"] = encode_matrix(flavour_matrix(row, masses, ys))
    payload = {
        "format": FORMAT, "model": model,
        "status": "SourceFactoredOrderedFlavourMatricesAtF_NotCanonicalWilsonTensor",
        "source": {**source_info, "running_json": str(running_path),
                   "running_sha256": digest(running_path)},
        "mu_F_gev": float(running["scales_gev"]["F"]),
        "heavy_masses_at_F_gev": [float(x) for x in masses],
        "heavy_flavour_mass_basis_diagnostics": basis_diag,
        "ordered_flavour_factor_count": len(rows),
        "operator_terms": rows,
        "source_CG_registry": seed.get("CGRegistry", []),
        "operator_template_definition": "Original Matchete TermInputForm with the two Yukawa factors and inverse MF set to 1. Its product with ordered_flavour_matrix_gev_inv reconstructs only the factorised flavour dependence, retaining every remaining symbolic field/CG/normalisation factor.",
        "full_general_yukawa_flavour_channels_retained": True,
        "external_lepton_order": "Matrix axes follow the two Yukawa factors in the exact Matchete term; see flavour_matrix_axes_external_indices. No unverified p/q or Majorana symmetrisation is applied.",
        "numeric_flavour_contractions_computed": True,
        "canonical_real_wilson_tensor_computed": False,
        "eft1_wilson_rge_computed": False,
        "scalar_threshold_matching_computed": False,
        "physical_matchete_rgbeta_dictionary_certified": False,
        "sequential_c5_computed": False,
    }
    save(target, payload)
    return {"model": model, "status": payload["status"],
            "operator_count": len(rows), "output": str(target)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sel = ap.add_mutually_exclusive_group(required=True)
    sel.add_argument("--all", action="store_true")
    sel.add_argument("--model", choices=MODELS)
    sel.add_argument("--models", help="Comma-separated models")
    ap.add_argument("--first-threshold-roots", help="Comma-separated root folders, highest priority first")
    ap.add_argument("--running-roots", help="Comma-separated root folders, highest priority first")
    ap.add_argument("--output-root", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)
    models = MODELS if args.all else (args.model,) if args.model else tuple(
        x.strip() for x in args.models.split(",") if x.strip())
    if not models or any(m not in MODELS for m in models) or len(set(models)) != len(models):
        ap.error("Invalid or duplicate model selection")
    f_roots = _root_paths(args.first_threshold_roots, DEFAULT_F_ROOTS)
    r_roots = _root_paths(args.running_roots, DEFAULT_R_ROOTS)
    output = ROOT / args.output_root
    results = []
    for i, model in enumerate(models, 1):
        try:
            item = process(model, f_roots, r_roots, output)
        except Exception as exc:
            item = {"model": model, "status": "Blocked", "error": f"{type(exc).__name__}: {exc}"}
            save(output / tag(model) / "error.json", item)
        results.append(item)
        print(f"[{i}/{len(models)}] {model}: {item['status']}"
              + (" — " + item["error"] if "error" in item else ""), flush=True)
        save(output / "summary.json", {
            "format": FORMAT, "results": results,
            "source_factored_numerical_count": sum(r["status"].startswith("SourceFactored") for r in results),
            "mixed_operator_source_count": sum(r["status"].startswith("VerifiedMixed") for r in results),
            "blocked_count": sum(r["status"] == "Blocked" for r in results),
            "fully_sequential_C5_certified": False,
        })
    print(f"Numerical source-factorized Wilson operators: {sum(r['status'].startswith('SourceFactored') for r in results)}/{len(models)}; mixed X/Y source-only: {sum(r['status'].startswith('VerifiedMixed') for r in results)}; full EFT1 running: not performed")
    return 2 if any(r["status"] == "Blocked" for r in results) else 0

# Dynamic fermion boundary and flavour-factor assembly
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Mapping

import numpy as np

# Common finite-matrix readers retained from the retired conditional leading-log bridge.
def require(ok: bool, message: str) -> None:
    if not bool(ok):
        raise ValueError('General T3 sequential leading log: ' + message)


def encode(a: np.ndarray) -> dict:
    v = np.asarray(a, complex)
    require(v.shape == (3, 3) and np.isfinite(v).all(), 'invalid 3x3 matrix')
    return {'real': v.real.tolist(), 'imag': v.imag.tolist()}


def decode_ordered_matrix(raw: Any) -> np.ndarray:
    if isinstance(raw, Mapping) and {'real','imag'} <= set(raw):
        v = np.asarray(raw['real'], float) + 1j * np.asarray(raw['imag'], float)
    else:
        v = np.asarray(raw, complex)
    require(v.shape == (3, 3) and np.isfinite(v).all(), 'invalid complex matrix')
    return v


MIXED = frozenset(('B_-1','C_-1'))
F_ROOTS = ('output/general_observable/fermion_first_self_fix_v2',
           'output/general_observable/fermion_first_all16_v1')


def _dense_operator(operators: list[dict], rows: list[dict], model: str
                   ) -> tuple[np.ndarray, tuple[int, ...], dict]:
    """Matchete ordered terms -> fully symmetric formal coefficient tensor."""
    from validation.rge.mixed_wilson_tensors import source_term_alignment
    from validation.rge.mixed_wilson_tensors import canonical_polynomial
    from validation.rge.mixed_wilson_tensors import distinct_orbit
    from Numerical.interfaces.OperatorBasis import scalar_basis

    basis = scalar_basis(model)
    n = basis.total_dimension-4
    require(n>0,'invalid heavy scalar dimension')
    by_index={int(row['source_index']):row for row in rows}
    tensors=[]; indices=[]; audits=[]
    for operator in operators:
        idx=int(operator['source_index'])
        if idx not in by_index:
            raise ValueError('Matchete source operator absent from aligned term list')
        align=source_term_alignment(operator,by_index[idx])
        perm=align['flavour_axis_permutation_for_lepton_order']
        ordered={}
        for component in operator['components']:
            i,j=component['lepton_su2']
            a,b=component['scalar_real']
            require(5<=a<=n+4 and 5<=b<=n+4,
                    f'{model}: unexpected Higgs leg at F tree LLSS threshold')
            val=decode_ordered_matrix(component['ordered_flavour_coefficient_gev_inv'])
            for p in range(3):
                for q in range(3):
                    x=complex(val[p,q])
                    if x==0:continue
                    flav=(p+1,q+1)
                    key=(i,flav[perm[0]],j,flav[perm[1]],a,b)
                    ordered[key]=ordered.get(key,0j)+x
        sym,_=canonical_polynomial(ordered)
        # The joint-scalar matcher uses C[flavour_p, flavour_q,
        # lepton_SU2_i, lepton_SU2_j, scalar_a, scalar_b], NOT the
        # interleaved ordering of the Matchete polynomial keys.
        C=np.zeros((3,3,2,2,n,n),complex)
        for key,coeff in sym.items():
            for i,p,j,q,a,b in distinct_orbit(key):
                C[p-1,q-1,i-1,j-1,a-5,b-5]=complex(coeff)
        require(np.isfinite(C).all(),'nonfinite normalized F-tree source tensor')
        require(np.allclose(C,C.transpose(1,0,3,2,4,5),rtol=1e-12,atol=1e-30),
                'fermion-threshold tensor violates combined lepton exchange')
        require(np.allclose(C,C.swapaxes(4,5),rtol=1e-12,atol=1e-30),
                'fermion-threshold tensor violates scalar exchange')
        tensors.append(C)
        indices.append(idx)
        audits.append({'source_index':idx,'raw_ordered_components':len(ordered),
                       'symmetric_orbits':len(sym),
                       'flavour_permutation':perm})
    require(bool(tensors),'Matchete tree source has no nonzero operators')
    return np.stack(tensors),tuple(indices),{
        'sources':audits,'heavy_real_scalar_count':n,
        'operator_symmetrisation':'exact commuting-spinor polynomial orbit average'}


def nonmixed_boundary(model: str, uv_state: Any, *, repo_root: Path,
                      mu_f: float = 1e5, f_roots: tuple[str, ...] = F_ROOTS):
    """Evaluate tree Wilson boundary using ACTUAL fitted muF state, all 14."""
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import (
        _first_threshold, _validate_seed, flavour_matrix, encode_matrix)
    from validation.matching.NativeCoefficients import prepare_heavy_flavour
    from Numerical.interfaces.OperatorBasis import project_ordered_term
    from validation.matching.scalar.adapter import SourceBoundary

    require(model not in MIXED,'mixed scalar matching has a separate source')
    roots=tuple(Path(repo_root)/x for x in f_roots)
    _status,seed_path,_certificate = _first_threshold(model,roots)
    doc=json.loads(seed_path.read_text(encoding='utf-8-sig'))
    terms=_validate_seed(doc,model)
    required={f['name'] for row in terms for f in row['factors']}
    masses,yukawas,heavy_diag=prepare_heavy_flavour(uv_state,required)
    operators=[]
    for row in terms:
        axes=[f['external_index'] for f in row['factors']]
        row['flavour_matrix_axes_external_indices']=axes
        row['ordered_flavour_matrix_gev_inv']=encode_matrix(
            flavour_matrix(row,masses,yukawas))
        operators.append(project_ordered_term(row,doc['CGRegistry'],model))
    by_source, indices, audit=_dense_operator(operators,terms,model)
    raw=np.sum(by_source,axis=0)
    require(abs(float(uv_state.mu_gev)-mu_f)<1e-6,
            'actual UV state is not at fermion matching threshold')
    signature=sha256((seed_path.read_bytes()+raw.tobytes())).hexdigest()
    n=raw.shape[-1]
    from validation.matching.scalar.benchmark_inputs import special_mass_v6_SPECIAL as SPECIAL, expected_special_labels
    if model in SPECIAL:
        labels=expected_special_labels(model)
    else:
        d1={'A':1,'B':2,'C':2,'D':3,'E':3}[model[0]]
        labels=tuple(['NewScalar1']*(2*d1)+['NewScalar2']*(n-2*d1))
    source=SourceBoundary(model,seed_path,signature,float(mu_f),raw,by_source,
                          indices,labels,False,'DynamicGeneralFermionTreeCandidate')
    return source,{
        'matched_source':str(seed_path),
        'f_tree_operator_count':len(terms),
        'Yukawa_types':sorted(required),
        'heavy_mass_eigenvalues_gev':np.asarray(masses,float).tolist(),
        'heavy_basis_diagnostics':str(heavy_diag),
        **audit,
        'absolute_matchete_to_weyl_normalization_certified':False}


def _matrix(raw: Any) -> np.ndarray:
    if isinstance(raw,Mapping) and {'real','imag'}<=set(raw):
        return np.asarray(raw['real'],float)+1j*np.asarray(raw['imag'],float)
    if isinstance(raw,list) and len(raw)==3:
        return np.array([[complex(float(v['real']),float(v['imag']))
                          if isinstance(v,Mapping) else complex(v) for v in row]
                         for row in raw],complex)
    return np.asarray(raw,complex)


def _heavy_bilinear(state: Any) -> np.ndarray:
    from validation.matching.NativeCoefficients import prepare_heavy_flavour
    masses,yukawas,_ = prepare_heavy_flavour(state,{'y1','y2'})
    a,b=yukawas['y1'],yukawas['y2']
    W=(a/masses[None,:])@b.T
    # The Majorana source contains both lepton orientations in its formal
    # commuting-spinor polynomial, so use the symmetrized external bilinear.
    return (W+W.T)/2


def mixed_reference_boundary(model: str, ref_source: Any,
                             reference_uv: Any, current_uv: Any):
    """Explicit B/C candidate flavour lift of CURRENT muF heavy-state inputs.

    Each source's original SU2/scalar component is a least-squares multiple
    of W_ref. Replacing it by W_new retains that component's reference CG.
    This approximation is NOT the yet-missing native mixed-tree factorisation.
    """
    from validation.matching.scalar.adapter import SourceBoundary
    require(model in MIXED and ref_source.model==model,'wrong mixed source')
    A=_heavy_bilinear(reference_uv)
    B=_heavy_bilinear(current_uv)
    den=float(np.vdot(A,A).real)
    require(den>1e-50 and np.isfinite(den),'reference heavy Yukawa bilinear vanishes')
    tensors=[]; max_res=0.
    for tensor in ref_source.by_source:
        # The release already stores tensor[p,q,i,j,a,b], with generation
        # axes first. Move SU(2)/scalar indices in front of generation axes
        # only for the reference-flavour least-squares contraction.
        require(tensor.ndim==6 and tensor.shape[:4]==(3,3,2,2),
                'mixed source tensor axes must be (flavour,flavour,SU2,SU2,scalar,scalar)')
        axes=np.transpose(tensor,(2,3,4,5,0,1))  # (i,j,a,b,p,q)
        geom=np.einsum('ijabpq,pq->ijab',axes,A.conj(),optimize=True)/den
        estimated=np.einsum('ijab,pq->ijabpq',geom,A,optimize=True)
        den_rel=max(float(np.linalg.norm(axes)),1e-40)
        max_res=max(max_res,float(np.linalg.norm(axes-estimated)/den_rel))
        updated=np.einsum('ijab,pq->pqijab',geom,B,optimize=True)
        # Preserve exact polynomial symmetry in the matcher ordering.
        updated=(updated+updated.transpose(1,0,3,2,4,5)
                 +updated.swapaxes(4,5)
                 +updated.transpose(1,0,3,2,5,4))/4
        tensors.append(updated)
    by=np.stack(tensors)
    raw=by.sum(axis=0)
    src=SourceBoundary(model,ref_source.path,
                       sha256(ref_source.hash.encode()+raw.tobytes()).hexdigest(),
                       ref_source.mu_f_gev,raw,by,ref_source.source_indices,
                       ref_source.labels,False,
                       'MixedReferenceSourceCG_FittedFlavourCandidate')
    return src,{'status':'provisional_mixed_mass_source_flavour_lift',
                'reference_bilinear_reconstruction_max_relative_residual':max_res,
                'reference_source':str(ref_source.path),
                'current_Yukawa_bilinear_norm':float(np.linalg.norm(B)),
                'spinor_factor_certified':False}


def uv_from_json(model: str, values: Mapping[str, Any], *, mu_f: float=1e5):
    """Minimal UV heavy-basis input from GeneralRunningBenchmark state dump."""
    from types import SimpleNamespace
    extra={x:_matrix(values[x]) for x in ('y1Conj','y2Conj') if x in values}
    required=('MF','y1','y2')
    missing=[x for x in required if x not in values]
    require(not missing,f'{model}: missing UV heavy inputs {missing}')
    return SimpleNamespace(mu_gev=mu_f,MF=_matrix(values['MF']),
             y1=_matrix(values['y1']),y2=_matrix(values['y2']),
             general_couplings=extra,
             representation=SimpleNamespace(majorana_fermion=model in MIXED))



# RunT3GeneralOrderedWilsonTensor independent reference
runt3generalorderedwilsontensor__doc = 'All-16 source-derived ordered Wilson real-component tensor stage.\n\nThis command is a physical-basis *precondition* for EFT1 gamma evolution,\nNOT a claim of completed general Wilson running or scalar-threshold C5.\n\n14 models: contract actual 3-heavy-flavour Matchete PL tree terms from the\nprevious full-general boundary and expand their CG/scalar factors into\nordered real components (Higgs real components 1..4 included in the index).\nThe six self-bilinear models retain distinct neutral real mass eigenfields.\n\nB_-1/C_-1: validate the CURRENT mu_F mass-basis Matchete LLSS source,\nwithout identifying historical or missing CG definitions as valid tensors.\nTheir native mixed-scalar tree exporter does not provide a CGRegistry in the\nsame format as RunMatching.wl, so source-to-real-tensor conversion is pending.\n\nOptional numerical Wilson evolution requires an *external* full gamma input\nwith exactly matching ordered tensor+flavour coordinates. No anomalous\nmatrix is invented and no gamma source is shipped with this batch.\n\nUsage:\n python -X utf8 -m validation.rge.wilson.RunT3GeneralWilsonBoundary --all\n python -X utf8 -m validation.rge.wilson.RunT3GeneralWilsonBoundary --model A_-4\n'



import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from Numerical.interfaces.OperatorBasis import project_ordered_term
from Numerical.running.Wilson import evolve_explicit_gamma

ROOT = Path(__file__).resolve().parents[3]
runt3generalorderedwilsontensor__MODELS = tuple(f"{family}_{alpha:+d}" for family, alphas in {
    "A": (-4, -2, 0), "B": (-3, -1, 1), "C": (-3, -1, 1),
    "D": (-2, 0, 2), "E": (-4, -2, 0, 2),
}.items() for alpha in alphas)
MIXED = frozenset(("B_-1", "C_-1"))
runt3generalorderedwilsontensor__FORMAT = "t3-ordered-source-flavour-and-real-scalar-tensor-v1"
BOUNDARY = Path("output/general_observable/general_wilson_boundary_v1")
SYNC = Path("output/general_observable/mixed_f_synchronised_v1")
OUT = Path("output/general_observable/ordered_wilson_tensor_v1")


def runt3generalorderedwilsontensor__tag(model: str) -> str:
    return model.replace("+", "p").replace("-", "m")


def absolute(path: str | Path) -> Path:
    p = Path(path)
    return p.resolve() if p.is_absolute() else (ROOT / p).resolve()


def load(path: Path) -> dict:
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"Not an object: {path}")
    return obj


def runt3generalorderedwilsontensor__save(path: Path, obj: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def flatten_for_gamma(operators: list[dict]) -> tuple[list[str], np.ndarray]:
    """Flatten ordered tensor components, without silent pair symmetrisation."""
    labels, data = [], []
    for operator in operators:
        source = operator["source_index"]
        for component in operator["components"]:
            i, j = component["lepton_su2"]
            a, b = component["scalar_real"]
            raw = component["ordered_flavour_coefficient_gev_inv"]
            matrix = np.asarray(raw["real"], dtype=float) + 1j * np.asarray(raw["imag"], dtype=float)
            if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
                raise ValueError("Invalid source-derived 3x3 tensor component")
            for p in range(3):
                for q in range(3):
                    labels.append(f"term{source}:L{i}{j}:S{a},{b}:F{p+1}{q+1}")
                    data.append(matrix[p, q])
    if len(labels) != len(set(labels)):
        raise ValueError("Repeated ordered tensor coordinate")
    return labels, np.asarray(data, dtype=complex)


def nonmixed(model: str, boundary_root: Path, output_root: Path,
             gamma_root: Path | None, *, max_gamma_dim: int = 2500) -> dict:
    src = boundary_root / runt3generalorderedwilsontensor__tag(model) / "wilson_boundary.json"
    b = load(src)
    if (b.get("format") != "t3-source-exact-F-tree-flavour-operator-handoff-v1" or
            b.get("model") != model or
            b.get("status") != "SourceFactoredOrderedFlavourMatricesAtF_NotCanonicalWilsonTensor" or
            b.get("numeric_flavour_contractions_computed") is not True or
            b.get("canonical_real_wilson_tensor_computed") is not False):
        raise ValueError(f"{model}: invalid numerical source-factorised Matchete boundary")
    source = b.get("source", {})
    for name, path_key in (("running_sha256", "running_json"),
                           ("matchete_operator_sha256", "matchete_operator_source"),
                           ("first_threshold_sha256", "first_threshold_certificate")):
        file = absolute(source[path_key])
        if not file.is_file() or sha(file) != source[name]:
            raise ValueError(f"{model}: stale or missing source: {path_key}")
    terms = b.get("operator_terms")
    cg = b.get("source_CG_registry")
    if not isinstance(terms, list) or not terms or not isinstance(cg, list):
        raise ValueError(f"{model}: missing exact Matchete operator terms/CG registry")
    operators = [project_ordered_term(t, cg, model) for t in terms]
    payload = {
        "format": runt3generalorderedwilsontensor__FORMAT, "model": model,
        "status": "OrderedNumericalRealComponentTensorFromMatchete",
        "source_boundary": str(src), "source_boundary_sha256": sha(src),
        "mu_F_gev": b["mu_F_gev"],
        "scalar_basis_explicit": True, "matchete_cg_contractions_retained": True,
        "external_three_family_flavour_order_not_symmetrized": True,
        "tree_operator_count_PL": len(operators),
        "total_ordered_real_component_count": sum(x["component_count"] for x in operators),
        "operators": operators,
        "canonical_C_ijab_normalization_certified": False,
        "physical_matchete_rgbeta_coupling_dictionary_certified": False,
        "full_eft1_wilson_anomalous_dimension_implemented": False,
        "eft1_wilson_rge_computed": False,
        "scalar_threshold_c5_computed": False,
    }
    dest = output_root / runt3generalorderedwilsontensor__tag(model) / "ordered_tensor.json"
    runt3generalorderedwilsontensor__save(dest, payload)
    report = {"model": model, "status": payload["status"],
              "tree_operator_count_PL": len(operators),
              "real_component_count": payload["total_ordered_real_component_count"],
              "tensor_file": str(dest), "eft1_wilson_rge_computed": False}
    if gamma_root is not None:
        gamma_path = gamma_root / runt3generalorderedwilsontensor__tag(model) / "gamma.json"
        if gamma_path.is_file():
            keys, initial = flatten_for_gamma(operators)
            if len(keys) > max_gamma_dim:
                raise ValueError(f"Gamma basis would have {len(keys)} coordinates; raise --max-gamma-dim explicitly")
            gamma = load(gamma_path)
            if gamma.get("matching_boundary_sha256") != sha(src):
                raise ValueError("Gamma source does not match the exact matched boundary")
            mu_s = float(gamma["mu_S_gev"])
            result = evolve_explicit_gamma(initial, keys, gamma, float(b["mu_F_gev"]), mu_s)
            runt3generalorderedwilsontensor__save(output_root / runt3generalorderedwilsontensor__tag(model) / "conditional_gamma_running.json", result)
            report.update(gamma_status=result["status"],
                          gamma_file=str(gamma_path),
                          conditional_wilson_running=True)
    return report


def mixed(model: str, sync_root: Path, output_root: Path) -> dict:
    """Validate current B/C tree source, fail closed on missing CG dictionary."""
    status_file = sync_root / runt3generalorderedwilsontensor__tag(model) / "status.json"
    s = load(status_file)
    if (s.get("model") != model or
            s.get("status") != "CurrentRunningMassBasisFThresholdTreeLLSSExported" or
            s.get("source_operator_matching_at_running_mu_F") is not True or
            s.get("historical_mu_S_basis_reused") is not False):
        raise ValueError(f"{model}: no current-F synchronized Matchete tree certificate")
    src = absolute(s["matched_llss_file"])
    mass_file = absolute(s["mass_basis_file"])
    running_file = absolute(s["running_file"])
    for p in (src, mass_file, running_file):
        if not p.is_file():
            raise FileNotFoundError(f"Missing synchronized B/C source {p}")
    basis = load(mass_file)
    provenance = basis.get("running_boundary_provenance", {})
    if provenance.get("running_sha256") != sha(running_file):
        raise ValueError("B/C mixed mass eigenbasis no longer matches running.json")
    if float(provenance.get("boundary_scale_gev", -1)) != float(s["mu_F_gev"]):
        raise ValueError("B/C scalar rotation not evaluated at the F threshold")
    if "GammaCC" not in src.read_text(encoding="utf-8"):
        raise ValueError("B/C source lacks an LLSS Majorana operator")
    result = {
        "format": runt3generalorderedwilsontensor__FORMAT, "model": model,
        "status": "SynchronizedMixedLLSSSource_CGAndFlavourTensorPending",
        "source_status_sha256": sha(status_file),
        "matched_llss_sha256": sha(src),
        "matched_llss_file": str(src),
        "mass_basis_file": str(mass_file),
        "mu_F_gev": s["mu_F_gev"],
        "scalar_fields": ["NewScalarX", "NewScalarY"],
        "scalar_masses_gev": s["scalar_eigenmasses_gev"],
        "raw_tree_llss_term_count": s["llss_term_count"],
        "current_running_basis_verified": True,
        "missing_source_item": "CGRegistry for X/Y native Matchete fields, plus exact source flavour-template factorisation",
        "canonical_C_ijab_normalization_certified": False,
        "eft1_wilson_rge_computed": False,
        "scalar_threshold_c5_computed": False,
    }
    runt3generalorderedwilsontensor__save(output_root / runt3generalorderedwilsontensor__tag(model) / "ordered_tensor_status.json", result)
    return {"model": model, "status": result["status"],
            "tree_operator_count_PL": None,
            "raw_llss_term_count": s["llss_term_count"],
            "eft1_wilson_rge_computed": False}


def runt3generalorderedwilsontensor__main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=runt3generalorderedwilsontensor__doc)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true")
    group.add_argument("--model", choices=runt3generalorderedwilsontensor__MODELS)
    group.add_argument("--models", help="Comma separated models")
    parser.add_argument("--boundary-root", type=Path, default=BOUNDARY)
    parser.add_argument("--synchronised-root", type=Path, default=SYNC)
    parser.add_argument("--output-root", type=Path, default=OUT)
    parser.add_argument("--gamma-root", type=Path,
                        help="Optional explicit exact-basis gamma matrix samples. No default gamma exists.")
    parser.add_argument("--max-gamma-dim", type=int, default=2500)
    args = parser.parse_args(argv)
    selection = runt3generalorderedwilsontensor__MODELS if args.all else (args.model,) if args.model else tuple(
        x.strip() for x in args.models.split(",") if x.strip())
    if not selection or len(set(selection)) != len(selection) or not set(selection) <= set(runt3generalorderedwilsontensor__MODELS):
        parser.error("Invalid/duplicate model selection")
    out = absolute(args.output_root)
    boundary = absolute(args.boundary_root)
    sync = absolute(args.synchronised_root)
    gamma = absolute(args.gamma_root) if args.gamma_root else None
    rows = []
    for i, model in enumerate(selection, 1):
        try:
            row = mixed(model, sync, out) if model in MIXED else nonmixed(
                model, boundary, out, gamma, max_gamma_dim=args.max_gamma_dim)
        except Exception as exc:
            row = {"model": model, "status": "Blocked", "error": f"{type(exc).__name__}: {exc}"}
            runt3generalorderedwilsontensor__save(out / runt3generalorderedwilsontensor__tag(model) / "error.json", row)
        rows.append(row)
        print(f"[{i}/{len(selection)}] {model}: {row['status']}"
              + ("; " + row["error"] if "error" in row else ""), flush=True)
        runt3generalorderedwilsontensor__save(out / "summary.json", {
            "format": runt3generalorderedwilsontensor__FORMAT, "results": rows,
            "ordered_real_tensor_count": sum(x["status"] == "OrderedNumericalRealComponentTensorFromMatchete" for x in rows),
            "synchronized_mixed_source_pending_count": sum(x["status"].startswith("SynchronizedMixedLLSS") for x in rows),
            "conditional_gamma_run_count": sum(x.get("conditional_wilson_running", False) for x in rows),
            "blocked_count": sum(x["status"] == "Blocked" for x in rows),
            "physical_sequential_matching_certified": False,
            "full_eft1_wilson_rge_implemented": False,
        })
    print("Ordered real tensors: " + str(sum(x["status"] == "OrderedNumericalRealComponentTensorFromMatchete" for x in rows))
          + "; mixed source pending CG registry: " + str(sum(x["status"].startswith("SynchronizedMixedLLSS") for x in rows))
          + "; physical EFT1 running: NOT CERTIFIED")
    return 1 if any(row["status"] == "Blocked" for row in rows) else 0



def _v59_entry_RunT3GeneralOrderedWilsonTensor():
    raise SystemExit(runt3generalorderedwilsontensor__main())


if __name__ == "__main__":
    raise SystemExit(main())

