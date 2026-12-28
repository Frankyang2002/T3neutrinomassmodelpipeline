"""Independent validation calculations: mixed wilson tensors.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

from hashlib import sha256
import json
import math
from pathlib import Path
import re
from typing import Any
from typing import Mapping
import numpy as np
from common.SourceHashes import text_sha256_matches
from validation.rge.GeneralT3SequentialLeadingLog import require
from Numerical.sources.OperatorBasis import project_ordered_term
from validation.rge.workflows.RunT3GeneralWilsonBoundary import _factors
from validation.rge.workflows.RunT3GeneralWilsonBoundary import _MF
from validation.rge.workflows.RunT3GeneralWilsonBoundary import flavour_matrix

# GeneralT3MixedExactFermionWilson reference
MIXED = ('B_-1', 'C_-1')
EXPECTED_PL = {'B_-1': 10, 'C_-1': 12}
SOURCE_ROOT = 'output/general_observable/ordered_wilson_tensor_v4'
_U = re.compile(
    r'(?P<bar>Bar\[)?Coupling\[(?P<name>T3MEU[12][12]),\s*\{\},\s*0\]'
    r'(?P<close>\])?'
)
# Numeric denominators may contain products such as 2*Sqrt[3]*MF (C_-1).
_DENOM = re.compile(
    r'/\(\s*(?:(?:\d+(?:/\d+)?|Sqrt\[\d+\])\s*\*\s*)+$'
)


def source_tag(model: str) -> str:
    require(model in MIXED, f'not a mixed Majorana model: {model}')
    return model.replace('-', 'm')


def read_native(model: str, root: Path) -> tuple[dict, list[dict], dict]:
    """Read exact saved PL terms and native CGs; never use reference flavour values."""
    directory = Path(root) / SOURCE_ROOT / source_tag(model)
    def read(name):
        path = directory / name
        obj = json.loads(path.read_text(encoding='utf-8-sig'))
        require(isinstance(obj, dict), f'{path}: expected JSON object')
        return obj
    source = read('source_flavour.json')
    cg = read('mixed_native_tree_llss_cg_registry.json')
    ordered = read('ordered_tensor.json')
    require(source.get('model') == cg.get('model') == ordered.get('model') == model,
            f'{model}: mixed source model mismatch')
    require(source.get('format') == 't3-mixed-factorised-LLSS-source-v1' and
            ordered.get('format') == 't3-mixed-native-matchete-ordered-tensor-v1' and
            cg.get('format') == 't3-mixed-matchete-native-cg-registry-v1',
            f'{model}: unexpected native mixed source format')
    require(source.get('source_status_sha256') == ordered.get('source_status_sha256')
            and source.get('source_mass_basis_sha256') == ordered.get('source_mass_basis_sha256')
            and source.get('llss_sha256') == ordered.get('source_synced_matchete_llss_sha256'),
            f'{model}: mixed source and CG-expanded operator provenance differs')
    cg_file = directory / 'mixed_native_tree_llss_cg_registry.json'
    require(text_sha256_matches(cg_file.read_bytes(), ordered.get('source_native_cg_sha256')),
            f'{model}: native CG registry checksum differs from saved operator source')
    require(source.get('mu_F_gev') == ordered.get('mu_F_gev') == 1e5,
            f'{model}: F threshold mismatch')
    terms = source.get('operator_terms')
    require(isinstance(terms, list), f'{model}: no native mixed term inventory')
    pl = [row for row in terms if row.get('chirality') == 'PL']
    require(len(pl) == EXPECTED_PL[model] and
            len(terms) == 2 * EXPECTED_PL[model] and
            len({row['source_index'] for row in pl}) == len(pl),
            f'{model}: incomplete PL/PR operator inventory')
    observed = {int(o['source_index']) for o in ordered.get('operators', [])}
    require(observed == {int(row['source_index']) for row in pl},
            f'{model}: saved ordered source differs from PL terms')
    registry = cg.get('CGRegistry')
    require(isinstance(registry, list) and len(registry) == (2 if model == 'B_-1' else 3),
            f'{model}: native CG registry incomplete')
    return source, pl, cg, ordered


def normalise_mixed_term(raw: str) -> dict:
    """Retain the exact symbolic scalar/spinor/CG source and ordered Yukawas.

    In particular recognise C(-1)'s 2*Sqrt[3]*MF denominator: the existing
    nonmixed normaliser only recognises a single numeric denominator factor.
    """
    from validation.rge.workflows.RunT3GeneralWilsonBoundary import _factors, _MF
    require(isinstance(raw, str) and 'GammaCC' in raw and 'Proj[-1]' in raw
            and 'Proj[1]' not in raw and 'Field[NewFermion' not in raw,
            'expected a PL F-tree LLSS term')
    factors = _factors(raw)
    require(len(factors) == 2 and len({f.heavy_index for f in factors}) == 1
            and len({f.external_index for f in factors}) == 2,
            'not a two-Yukawa Majorana source with one internal heavy index')
    mf = list(_MF.finditer(raw))
    require(len(mf) == 1 and (mf[0].group('bar') is None) ==
            (mf[0].group('close') is None), 'expected one balanced MF factor')
    mass = mf[0]
    require(mass.group('internal') in (None, factors[0].heavy_index),
            'heavy mass/Yukawa flavour indices disagree')
    pre = raw[:mass.start()].rstrip()
    require(pre.endswith('/') or (_DENOM.search(pre) is not None and
            raw[mass.end():].lstrip().startswith(')')),
            'unrecognised inverse heavy-fermion mass denominator')
    spans = sorted([f.span for f in factors] + [mass.span()])
    require(not any(x[1] > y[0] for x,y in zip(spans,spans[1:])),
            'overlapping flavour factors')
    replaced = raw
    for a,b in reversed(spans):
        replaced = replaced[:a] + '1' + replaced[b:]
    require(not re.search(r'Coupling\[(?:MF|y1|y2|y1Conj|y2Conj)\b', replaced),
            'unreplaced Yukawa or MF source factor')
    return {
        'operator_template_unit_flavor_inputform': replaced,
        'factors': [dict(name=f.name,conjugated=f.conjugated,
                        external_index=f.external_index,
                        heavy_index=f.heavy_index) for f in factors],
        'flavour_matrix_axes_external_indices': [f.external_index for f in factors],
        'symmetric_flavour_combination_assumed': False,
    }


def insert_current_mixing(template: str, U: np.ndarray) -> tuple[str,tuple[str,...]]:
    """Replace only native T3MEUij vertices by current fitted U, preserving Bar."""
    U = np.asarray(U, complex)
    require(U.shape == (2,2) and np.isfinite(U).all(), 'expected finite 2x2 U')
    seen=[]
    def substitute(match):
        require((match.group('bar') is None) == (match.group('close') is None),
                'unbalanced Matchete Bar[U]')
        key=match.group('name')
        z=complex(U[int(key[-2])-1,int(key[-1])-1])
        if match.group('bar') is not None:
            z=z.conjugate()
        seen.append(key)
        return f'({z.real:.17g}+({z.imag:.17g})*I)'
    result=_U.sub(substitute,template)
    require(bool(seen) and 'Coupling[T3MEU' not in result and
            'Bar[Coupling[T3MEU' not in result and 'Coupling[' not in result,
            'missing/unreplaced current scalar-mixing spurion')
    return result,tuple(seen)


def archived_reference_reproduction(model: str, pl: list[dict], cg: dict,
                                   ordered: dict) -> float:
    """Regenerate the archived *ordered* source from its own native CGs.

    This is a regression and provenance check, not the new fitted flavour
    evaluation. Dynamic matching below starts from original symbolic terms.
    """
    from Numerical.sources.OperatorBasis import project_ordered_term
    from validation.rge.GeneralT3SequentialLeadingLog import decode
    saved = {int(x['source_index']): x for x in ordered['operators']}
    worst = 0.0
    for term in pl:
        idx = int(term['source_index'])
        observed = project_ordered_term(term, cg['CGRegistry'], model)
        reference = saved[idx]
        def components(obj):
            return {(tuple(x['lepton_su2']), tuple(x['scalar_real'])):
                    decode(x['ordered_flavour_coefficient_gev_inv'])
                    for x in obj['components']}
        a,b = components(observed),components(reference)
        require(set(a)==set(b), f'{model} PL {idx}: archived CG component keys changed')
        scale=max((float(np.linalg.norm(x)) for x in b.values()),default=0.0)
        difference=max((float(np.linalg.norm(a[k]-b[k])) for k in a),default=0.0)
        residual=difference/max(scale,1e-35)
        require(residual < 5e-10,
                f'{model} PL {idx}: cannot reproduce saved native CG components '
                f'(relative discrepancy {residual:.3g})')
        worst=max(worst,residual)
    return worst


def project_source(model: str, source: dict, pl: list[dict], cg: dict,
                   masses: np.ndarray, yukawas: Mapping[str,np.ndarray],
                   U: np.ndarray):
    from Numerical.sources.OperatorBasis import project_ordered_term
    from validation.rge.GeneralT3DynamicFermionWilson import _dense_operator
    from validation.rge.workflows.RunT3GeneralWilsonBoundary import flavour_matrix, encode_matrix
    operator_rows=[]; rows=[]; source_metadata=[]
    for saved in pl:
        row=normalise_mixed_term(saved['source_term_inputform'])
        row['source_index']=int(saved['source_index'])
        exact,seen=insert_current_mixing(row['operator_template_unit_flavor_inputform'],U)
        row['operator_template_unit_flavor_inputform']=exact
        # Validate that every distinct source U spurion survives dynamically.
        require(set(seen)==set(saved['spurion_names']),
                f'{model} PL {row["source_index"]}: source mixing inventory differs')
        assert_factors = saved['factors']
        require(row['factors']==assert_factors and
                row['flavour_matrix_axes_external_indices'] ==
                saved['flavour_matrix_axes_external_indices'],
                f'{model} PL {row["source_index"]}: source flavour inventory differs')
        W=flavour_matrix(row,masses,yukawas)
        row['ordered_flavour_matrix_gev_inv']=encode_matrix(W)
        operator=project_ordered_term(row,cg['CGRegistry'],model)
        operator_rows.append(operator)
        rows.append(row)
        source_metadata.append({'source_index':row['source_index'],
                 'yukawa_pair':[x['name'] for x in row['factors']],
                 'conjugated':[x['conjugated'] for x in row['factors']],
                 'scalar_mixings':list(seen),
                 'ordered_bilinear_frobenius':float(np.linalg.norm(W))})
    by, indices, polynomial_audit = _dense_operator(operator_rows,rows,model)
    return by,indices,source_metadata,polynomial_audit


def mixed_exact_boundary(model: str, uv_state: Any, scalar_state: Mapping,
                         *, repo_root: Path, mu_f: float=1e5):
    """Actual fitted Majorana flavour, all source CGs, and current U(muS)."""
    from Numerical.sources.NativeCoefficients import prepare_heavy_flavour
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
    from validation.matching.joint_scalar.fermion_boundary_bridge import SourceBoundary
    from validation.matching.joint_scalar.benchmark_inputs import expected_special_labels

    require(model in MIXED and abs(float(uv_state.mu_gev)-mu_f) <= 1e-6,
            'invalid mixed model or F matching scale')
    src,pl,cg,archived=read_native(model,repo_root)
    archived_residual=archived_reference_reproduction(model,pl,cg,archived)
    m1=float(scalar_state['mS1Sq']);m2=float(scalar_state['mS2Sq'])
    mu=scalar_state['muT3GeneralS1S2']
    if isinstance(mu,Mapping) and {'real','imag'} <= set(mu):
        mu=complex(float(mu['real']),float(mu['imag']))
    else:
        mu=complex(mu)
    basis=MixedDoubletMassBasis.build(model,m1,m2,mu)
    require(not basis.tachyonic and not basis.degenerate and
            float(min(basis.eigenvalues_sq))>0,
            'mixed scalar X/Y mass basis invalid')
    U=np.asarray(basis.U,complex)
    masses,ys,heavy_audit=prepare_heavy_flavour(uv_state,{'y1','y2'})
    by,indices,terms,audit=project_source(model,src,pl,cg,masses,ys,U)
    C=np.sum(by,axis=0)
    require(C.shape==(3,3,2,2,8,8) and np.isfinite(C).all(),
            'invalid source-exact mixed LLSS dimension')
    release_path=Path(repo_root)/SOURCE_ROOT/source_tag(model)/'source_flavour.json'
    signature=sha256(release_path.read_bytes()+C.tobytes()).hexdigest()
    source=SourceBoundary(model,release_path,signature,float(mu_f),C,by,
               indices,expected_special_labels(model),False,
               'MixedNativeCG_ExactMajoranaFlavour_MuSMixingCandidate')
    info={'status':'source_exact_mixed_native_CG_candidate',
          'source_path':str(release_path),
          'source_sha256':sha256(release_path.read_bytes()).hexdigest(),
          'source_count':len(pl),'source_indices':list(indices),
          'archived_native_CG_reproduction_relative_residual':archived_residual,
          'distinct_yukawa_pairs':sorted({tuple(x['yukawa_pair']) for x in terms}),
          'mixing_U_muS':{'real':U.real.tolist(),'imag':U.imag.tolist()},
          'heavy_mass_eigenvalues_gev':np.asarray(masses,float).tolist(),
          'heavy_basis_diagnostics':str(heavy_audit),
          'operator_details':terms, **audit,
          'muF_to_muS_scalar_basis_identification_assumed':True,
          'spinor_normalization_certified':False,
          'independent_hard_matching_computed':False}
    return source, info

# GeneralT3MixedWilsonTensor reference
FORMAT = "t3-mixed-native-matchete-ordered-tensor-v1"
_SPURION = re.compile(r"(?P<bar>Bar\[)?Coupling\[(?P<name>T3MEU[12][12]),\s*\{\},\s*0\](?P<close>\])?")
_ALL_COUPLING = re.compile(r"Coupling\[([^,\]]+)")


def sha(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def read_json(path: Path) -> dict:
    obj = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if not isinstance(obj, dict):
        raise ValueError(f"Expected JSON object: {path}")
    return obj


def save_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _is_matchete_sum_separator(c: str, levels: tuple[int, int, int]) -> bool:
    return c in "+-" and levels == (0, 0, 0)


def split_matchete_sum(raw: str) -> list[str]:
    """Expand a flattened InputForm Plus into signed terms without SymPy guesses.

    Matchete prints complete multiplicative expressions surrounded by (), so
    minus/plus signs *inside* those factors are never regarded as Plus heads.
    """
    text = raw.strip()
    if not text:
        raise ValueError("Empty LLSS source")
    starts = []
    sq = curly = paren = 0
    start = 0
    for i, c in enumerate(text):
        if c == "[": sq += 1
        elif c == "]": sq -= 1
        elif c == "{": curly += 1
        elif c == "}": curly -= 1
        elif c == "(": paren += 1
        elif c == ")": paren -= 1
        elif _is_matchete_sum_separator(c, (sq, curly, paren)) and i != start:
            # '+'/'-' may also occur in a Mathematica scientific exponent.
            if i and text[i-1] in "eE" and i + 1 < len(text) and text[i+1].isdigit():
                continue
            starts.append(text[start:i].strip())
            start = i
        if min(sq, curly, paren) < 0:
            raise ValueError("Unbalanced LLSS expression")
    if (sq, curly, paren) != (0, 0, 0):
        raise ValueError("Unbalanced LLSS expression")
    starts.append(text[start:].strip())
    result = []
    for term in starts:
        if term.startswith("+"):
            term = term[1:].strip()
        if not term or term in ("-", "+") or "GammaCC" not in term:
            raise ValueError("Non-LLSS/empty term in matched source")
        result.append(term)
    return result


def _complex_matrix(obj: Any, shape: tuple[int, int]) -> np.ndarray:
    if not isinstance(obj, Mapping) or set(obj) != {"real", "imag"}:
        raise ValueError("Invalid complex matrix encoding")
    array = np.asarray(obj["real"], dtype=float) + 1j * np.asarray(obj["imag"], dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError("Invalid finite complex matrix shape")
    return array


def _decode_complex(z: Any) -> complex:
    if isinstance(z, Mapping) and set(z) == {"real", "imag"}:
        out = complex(float(z["real"]), float(z["imag"]))
    else:
        raise ValueError("Malformed complex value")
    if not np.isfinite(out.real) or not np.isfinite(out.imag):
        raise ValueError("Nonfinite complex value")
    return out


def _spurion_map(basis: Mapping[str, Any]) -> dict[str, complex]:
    mat = _complex_matrix(basis["basis"]["unitary_flavour_rotation_U"], (2, 2))
    if not np.allclose(mat.conj().T @ mat, np.eye(2), atol=1e-10, rtol=1e-10):
        raise ValueError("Uncertified scalar rotation U")
    return {f"T3MEU{i+1}{j+1}": complex(mat[i,j]) for i in range(2) for j in range(2)}


def factorise_matched_term(raw: str, index: int, spurions: Mapping[str, complex]) -> dict:
    """Remove exactly 2 ordered y and 1 inverse MF; retain ALL other terms.

    Spurion couplings are numerically substituted only after their four values
    have been validated against the synchronized scalar mass-basis U.
    """
    factors = _factors(raw)
    if len(factors) != 2 or len({f.heavy_index for f in factors}) != 1:
        raise ValueError(f"Term {index}: requires two Yukawas with common internal flavour")
    if len({f.external_index for f in factors}) != 2:
        raise ValueError(f"Term {index}: external flavour labels must be distinct")
    if any(f.name not in ("y1", "y2") for f in factors):
        raise ValueError(f"Term {index}: unsupported source Yukawa convention")
    mf = list(_MF.finditer(raw))
    if len(mf) != 1:
        raise ValueError(f"Term {index}: expected one heavy MF denominator")
    mass = mf[0]
    if mass.group("bar") or mass.group("close") or (
        mass.group("internal") not in (None, factors[0].heavy_index)
    ):
        raise ValueError(f"Term {index}: malformed MF factor")
    # The source has exactly one inverse mass. In all supplied Matchete terms
    # it occurs after '/', followed by a closing ')' possibly with products.
    before = raw[:mass.start()]
    if not (re.search(r"/\s*$", before) or
            re.search(r"/\s*\([^()]*\*\s*$", before)):
        raise ValueError(f"Term {index}: heavy mass must occur in denominator")
    original = raw
    if ("Proj[1]" in original) == ("Proj[-1]" in original):
        raise ValueError(f"Term {index}: missing or ambiguous chirality")
    # This MUST match RunMatching.wl's native Matchete convention:
    # Proj[-1] is the holomorphic L^T GammaCC PL L operator; Proj[1]
    # accompanies the Bar[L] ... Transp[Bar[L]] Hermitian conjugate.
    # The earlier mixed parser accidentally inverted the two labels.
    chirality = "PL" if "Proj[-1]" in original else "PR"
    if chirality == "PL":
        if "Transp[Field[l," not in original or "Transp[Bar[Field[l," in original:
            raise ValueError(f"Term {index}: PL projector does not have L^T GammaCC L")
    else:
        if "Transp[Bar[Field[l," not in original or "Transp[Field[l," in original:
            raise ValueError(f"Term {index}: PR projector does not have barred-lepton conjugate structure")
    matches = sorted([f.span for f in factors] + [mass.span()], reverse=True)
    for a, b in matches:
        raw = raw[:a] + "1" + raw[b:]
    if re.search(r"Coupling\[(?:MF|y1|y2)\b", raw):
        raise ValueError(f"Term {index}: residual source Yukawa/MF factor")
    seen = {m.group("name") for m in _SPURION.finditer(raw)}
    if seen - set(spurions):
        raise ValueError(f"Term {index}: undefined scalar U spurion")
    def number_text(z: complex) -> str:
        return f"({z.real:.17g}+({z.imag:.17g})*I)"
    def replace_spurion(match: re.Match[str]) -> str:
        barred = match.group("bar") is not None
        if barred != (match.group("close") is not None):
            raise ValueError(f"Term {index}: malformed barred mixing spurion")
        value = spurions[match.group("name")]
        return number_text(value.conjugate() if barred else value)
    template = _SPURION.sub(replace_spurion, raw)
    remaining = _ALL_COUPLING.findall(template)
    if remaining:
        raise ValueError(f"Term {index}: unsupported couplings remain: {remaining}")
    return {
        "source_index": index,
        "chirality": chirality,
        "operator_template_unit_flavor_inputform": template,
        "source_term_inputform": original,
        "factors": [{"name": f.name, "conjugated": f.conjugated,
                     "external_index": f.external_index, "heavy_index": f.heavy_index}
                    for f in factors],
        "flavour_matrix_axes_external_indices": [f.external_index for f in factors],
        "spurion_names": sorted(seen),
        "symmetric_flavour_combination_assumed": False,
    }


def build_mixed_source_terms(model: str, llss: str, basis: Mapping[str, Any],
                             masses: np.ndarray, yukawas: Mapping[str, np.ndarray],
                             *, expected_count: int | None = None) -> list[dict]:
    if model not in MIXED or basis.get("model") != model:
        raise ValueError("Model/mass-basis mismatch")
    terms = split_matchete_sum(llss)
    if expected_count is not None and len(terms) != expected_count:
        raise ValueError(f"{model}: {len(terms)} LLSS terms, expected {expected_count}")
    spurions = _spurion_map(basis)
    out = []
    for i, raw in enumerate(terms, 1):
        item = factorise_matched_term(raw, i, spurions)
        mat = flavour_matrix(item, masses, yukawas)
        item["ordered_flavour_matrix_gev_inv"] = {
            "real": mat.real.tolist(), "imag": mat.imag.tolist(),
            "frobenius_norm": float(np.linalg.norm(mat)),
        }
        out.append(item)
    return out


def _cg_used(terms: list[dict]) -> set[str]:
    from RGE.running.intermediate.tensors.WilsonTensorAdapter import _find_wilson_cg_calls
    used = set()
    for term in terms:
        for call in _find_wilson_cg_calls(term["operator_template_unit_flavor_inputform"]):
            used.add(call.name)
    return used


def project_mixed_terms(model: str, terms: list[dict], registry_payload: Mapping[str, Any]) -> list[dict]:
    if model not in MIXED or registry_payload.get("model") != model or (
        registry_payload.get("format") != "t3-mixed-matchete-native-cg-registry-v1"
    ):
        raise ValueError("CG registry provenance mismatch")
    registry = registry_payload.get("CGRegistry")
    if not isinstance(registry, list):
        raise ValueError("Matchete CG registry missing")
    names = [entry["Name"] for entry in registry]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate CG definitions")
    selected = [t for t in terms if t["chirality"] == "PL"]
    if len(selected) != len(terms)//2 or not selected:
        raise ValueError("No complete PL/PR source inventory")
    required = _cg_used(terms)
    if required != set(names):
        raise ValueError(f"Missing/unexpected CG entries: needed={required}, actual={set(names)}")
    return [project_ordered_term(t, registry, model) for t in selected]
