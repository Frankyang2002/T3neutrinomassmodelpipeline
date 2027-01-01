"""Independent validation calculations: mixed wilson tensors.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations
import sys as _v59_sys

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
from validation.rge.wilson.RunT3GeneralWilsonBoundary import require
from Numerical.interfaces.OperatorBasis import project_ordered_term
from validation.rge.wilson.RunT3GeneralWilsonBoundary import _factors
from validation.rge.wilson.RunT3GeneralWilsonBoundary import _MF
from validation.rge.wilson.RunT3GeneralWilsonBoundary import flavour_matrix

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
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import _factors, _MF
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
    from Numerical.interfaces.OperatorBasis import project_ordered_term
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import decode_ordered_matrix as decode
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
    from Numerical.interfaces.OperatorBasis import project_ordered_term
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import _dense_operator
    from validation.rge.wilson.RunT3GeneralWilsonBoundary import flavour_matrix, encode_matrix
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
    from validation.matching.NativeCoefficients import prepare_heavy_flavour
    from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
    from validation.matching.scalar.adapter import SourceBoundary
    from validation.matching.scalar.benchmark_inputs import expected_special_labels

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


# GeneralT3WilsonPolynomialBatch independent reference
generalt3wilsonpolynomialbatch__doc = 'All-16 Matchete ordered LLSS -> symmetric *polynomial* Wilson coordinates.\n\nThis is a representation/axis bridge, NOT a Matchete-to-master spinor\nnormalisation certificate. The formal polynomial is\n\n    P(T) = sum T[i,p,j,q,a,b] psi[i,p] psi[j,q] phi[a] phi[b],\n\nwhere the psi symbols represent symmetric Weyl bilinears and phi are real\ncommuting scalar coordinates. Every PL source term is aligned independently\nagainst its original Matchete lepton/flavour dummies *before* terms are summed.\n\nThe independent orbit coefficient is (sum of source entries in that orbit) /\nnumber of distinct ordered orbit members (1, 2, or 4). Expanding the result\nas a separately symmetric tensor reconstructs P exactly, without discarding\nantisymmetric physical operators or introducing a guessed EFT normalisation.\n\nNo Lagrangian, boundary or RGE files are modified by this module.\n'

from collections import defaultdict
from hashlib import sha256
import math
from pathlib import Path
import re
from typing import Any, Mapping

import numpy as np

from Numerical.interfaces.OperatorBasis import scalar_basis
from Numerical.running.Wilson import FORMAT as ORDERED_FORMAT
from Numerical.running.Wilson import STATUS as ORDERED_STATUS
from Numerical.running.Wilson import boundary_coordinates
from Numerical.running.Wilson import read_json as generalt3wilsonpolynomialbatch__read_json

generalt3wilsonpolynomialbatch__FORMAT = 't3-general-16-polynomial-wilson-bridge-v1'
STATUS = 'PolynomialRepresentativeVerified_NotSpinorNormalisation'
Key = tuple[int, int, int, int, int, int]  # SU2, flavour, SU2, flavour, real scalar, real scalar

# Flavour indices are attached to the lepton fields, not inferred from the
# order of Yukawa matrices. This pattern also matches nested NCM/Transp/Bar.
_LEPTON = re.compile(
    r'Field\[l,\s*Fermion,\s*\{\s*'
    r'Index\[(?P<su2>[^,\]]+),\s*SU2L\[fund\]\],\s*'
    r'Index\[(?P<flavour>[^,\]]+),\s*Flavor\]'
)


def _require(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError(reason)


def _finite_matrix(raw: Mapping[str, Any]) -> np.ndarray:
    _require(isinstance(raw, Mapping) and 'real' in raw and 'imag' in raw,
             'Missing finite complex 3x3 flavour matrix')
    a = np.asarray(raw['real'], dtype=float) + 1j*np.asarray(raw['imag'], dtype=float)
    _require(a.shape == (3, 3) and bool(np.isfinite(a).all()),
             'Expected finite complex 3x3 flavour matrix')
    return a


def _digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def _parse_leptons(template: str) -> tuple[tuple[str, str], tuple[str, str]]:
    _require(isinstance(template, str) and 'GammaCC' in template,
             'Missing exact Matchete LLSS template')
    matched = tuple((m.group('su2').strip(), m.group('flavour').strip())
                    for m in _LEPTON.finditer(template))
    _require(len(matched) == 2, 'Expected exactly two external Matchete lepton fields')
    _require(len({v[0] for v in matched}) == 2 and
             len({v[1] for v in matched}) == 2,
             'External lepton SU2/flavour dummy labels are not distinguishable')
    return matched[0], matched[1]


def source_term_alignment(operator: Mapping[str, Any],
                          source_term: Mapping[str, Any]) -> dict:
    """Verify permutation against exact lepton-field order and Yukawa axes."""
    _require(operator.get('source_index') == source_term.get('source_index'),
             'Source term index does not match ordered tensor')
    axes = source_term.get('flavour_matrix_axes_external_indices')
    _require(isinstance(axes, list) and len(axes) == 2 and
             all(isinstance(x, str) for x in axes) and axes[0] != axes[1],
             'Missing distinct numerical flavour matrix axes')
    _require(operator.get('flavour_matrix_axes_external_indices') == axes,
             'Ordered tensor and original source flavour axes disagree')
    factors = source_term.get('factors')
    _require(isinstance(factors, list) and len(factors) == 2 and
             [f.get('external_index') for f in factors] == axes,
             'Source Yukawa factors do not reproduce matrix axis metadata')
    legs = _parse_leptons(source_term.get('operator_template_unit_flavor_inputform'))
    try:
        permutation = tuple(axes.index(flav) for _, flav in legs)
    except ValueError as exc:
        raise ValueError('Lepton flavour label absent from Yukawa axes') from exc
    _require(sorted(permutation) == [0, 1], 'Lepton-to-flavour axis mapping ambiguous')
    # The projector assigns its L_i,L_j in *first-occurrence* lepton order.
    # Reject changed templates rather than silently permute the wrong legs.
    _require(len({su2 for su2, _ in legs}) == 2,
             'Projector SU2 dummy order ambiguous')
    return {
        'source_index': int(operator['source_index']),
        'lepton_field_dummies': [
            {'su2': s, 'flavour': f} for s, f in legs
        ],
        'matrix_flavour_axes': list(axes),
        'flavour_axis_permutation_for_lepton_order': list(permutation),
    }


def load_source_terms(model: str, ordered: Mapping[str, Any],
                      source: Mapping[str, Any]) -> dict[int, Mapping[str, Any]]:
    """Source metadata only, no stale or mismatched operator inventory."""
    _require(source.get('model') == model, 'Original source model mismatch')
    _require(isinstance(source.get('mu_F_gev'), (int,float)) and
             float(source['mu_F_gev']) == float(ordered['mu_F_gev']),
             'Source and projected tensor fermion threshold scales disagree')
    if model in ('B_-1', 'C_-1'):
        _require(source.get('format') == 't3-mixed-factorised-LLSS-source-v1' and
                 source.get('status') == 'NumericalOrderedSourceFlavourCGExported',
                 'Unverified mixed native-Matchete source inventory')
        # Both JSON artifacts originate in the same successful matching run.
        # A changed U/LLSS export must not be combined with stale CG tensors.
        for old_key, source_key in (
            ('source_status_sha256', 'source_status_sha256'),
            ('source_mass_basis_sha256', 'source_mass_basis_sha256'),
            ('source_native_fresh_llss_sha256', 'llss_sha256'),
        ):
            _require(ordered.get(old_key) == source.get(source_key) and
                     isinstance(ordered.get(old_key), str) and
                     len(ordered[old_key]) == 64,
                     'Mixed source and projected tensor provenance mismatch: ' + old_key)
        terms = [t for t in source.get('operator_terms', [])
                 if t.get('chirality') == 'PL']
        _require(bool(terms) and len(source['operator_terms']) == 2 * len(terms),
                 'Incomplete mixed PL/PR source inventory')
    else:
        _require(source.get('format') == 't3-source-exact-F-tree-flavour-operator-handoff-v1'
                 and source.get('status') ==
                 'SourceFactoredOrderedFlavourMatricesAtF_NotCanonicalWilsonTensor',
                 'Unverified ordinary Matchete flavour boundary')
        terms = source.get('operator_terms')
    _require(isinstance(terms, list) and len(terms) == ordered.get('tree_operator_count_PL'),
             'PL source count does not match ordered tensors')
    out: dict[int, Mapping[str, Any]] = {}
    for t in terms:
        ix = t.get('source_index')
        _require(isinstance(ix, int) and ix > 0 and ix not in out,
                 'Duplicate or invalid original Matchete source index')
        out[ix] = t
    _require({op.get('source_index') for op in ordered['operators']} == set(out),
             'Original and projected PL source indices disagree')
    return out


def ordered_aligned_components(model: str, ordered: Mapping[str, Any],
                               source: Mapping[str, Any]) -> tuple[dict[Key, complex], list[dict], dict]:
    """Reassemble aligned three-flavour tensor; rekey BEFORE source summation."""
    _, _, info = boundary_coordinates(ordered, model)  # full v3 validation
    terms = load_source_terms(model, ordered, source)
    raw: dict[Key, complex] = defaultdict(complex)
    alignments = []
    component_count = 0
    for operator in ordered['operators']:
        alignment = source_term_alignment(operator, terms[operator['source_index']])
        perm = alignment['flavour_axis_permutation_for_lepton_order']
        alignments.append(alignment)
        component_count += len(operator['components'])
        for entry in operator['components']:
            i, j = entry['lepton_su2']
            a, b = entry['scalar_real']
            matrix = _finite_matrix(entry['ordered_flavour_coefficient_gev_inv'])
            for p in range(3):
                for q in range(3):
                    z = complex(matrix[p, q])
                    if z == 0j:
                        continue
                    flav = (p + 1, q + 1)
                    raw[(i, flav[perm[0]], j, flav[perm[1]], a, b)] += z
    _require(bool(raw), 'All source Wilson components are zero')
    # Keep actual initial support; exact zero cancellation is allowed.
    aligned = {k: v for k, v in raw.items() if v != 0j}
    _require(bool(aligned), 'All source Wilson components cancel')
    return aligned, alignments, {**info,
        'source_component_count': component_count,
        'source_nonzero_aligned_coordinates': len(aligned)}


def canonical_key(key: Key) -> Key:
    i, p, j, q, a, b = key
    _require(i in (1,2) and j in (1,2) and p in (1,2,3) and q in (1,2,3),
             'Invalid lepton SU2/flavour coordinate')
    _require(a > 0 and b > 0, 'Invalid scalar coordinate')
    if (i, p) > (j, q):
        i, p, j, q = j, q, i, p
    if a > b:
        a, b = b, a
    return (i,p,j,q,a,b)


def distinct_orbit(key: Key) -> tuple[Key, ...]:
    k = canonical_key(key)
    i,p,j,q,a,b = k
    members = {(i,p,j,q,a,b), (j,q,i,p,a,b),
               (i,p,j,q,b,a), (j,q,i,p,b,a)}
    return tuple(sorted(members))


def canonical_polynomial(tensor: Mapping[Key, complex]) -> tuple[dict[Key, complex], dict[Key, complex]]:
    """Return independent canonical tensor and actual polynomial monomial sums.

    If a monomial has orbit size m, C_sym=value/m on each distinct ordered
    coordinate. The output carries only one representative plus orbit size.
    """
    grouped: dict[Key, complex] = defaultdict(complex)
    for k, v in tensor.items():
        _require(len(k) == 6 and math.isfinite(complex(v).real) and
                 math.isfinite(complex(v).imag), 'Invalid finite aligned tensor')
        grouped[canonical_key(k)] += complex(v)
    monomials = {k:z for k,z in grouped.items() if z != 0j}
    independent = {k:z/len(distinct_orbit(k)) for k,z in monomials.items()}
    return independent, monomials


def polynomial_identity(tensor: Mapping[Key, complex],
                        independent: Mapping[Key, complex]) -> dict:
    """Compare all source monomials with expansion of the symmetric tensor."""
    reconstructed: dict[Key, complex] = defaultdict(complex)
    for key, z in independent.items():
        _require(key == canonical_key(key), 'Noncanonical independent coordinate')
        for member in distinct_orbit(key):
            reconstructed[canonical_key(member)] += complex(z)
    original_grouped: dict[Key, complex] = defaultdict(complex)
    for key, value in tensor.items():
        original_grouped[canonical_key(key)] += complex(value)
    keys = set(original_grouped) | set(reconstructed)
    delta = np.asarray([original_grouped.get(k,0j) - reconstructed.get(k,0j)
                        for k in sorted(keys)], dtype=complex)
    norm = np.linalg.norm(list(original_grouped.values()))
    err = np.linalg.norm(delta)
    return {
        'source_monomial_count': sum(v != 0 for v in original_grouped.values()),
        'symmetric_monomial_count': sum(v != 0 for v in reconstructed.values()),
        'max_absolute_monomial_difference_gev_inv':float(max((abs(v) for v in delta), default=0.0)),
        'relative_monomial_difference':float(err / max(float(norm), 1e-300)),
        'preserved_to_numerical_precision': bool(err <= 3e-12 * max(float(norm), 1e-300)),
    }


def encode_independent_tensor(independent: Mapping[Key, complex],
                              dimension: int) -> list[dict]:
    rows = []
    for k, z in sorted(independent.items()):
        _require(k[4] <= dimension and k[5] <= dimension,
                 'Scalar index exceeds real model dimension')
        rows.append({'coordinate':list(k),
                     'coefficient_real':float(z.real), 'coefficient_imag':float(z.imag),
                     'orbit_size':len(distinct_orbit(k))})
    return rows


def build_polynomial_bridge(model: str, ordered: Mapping[str, Any],
                            source: Mapping[str, Any]) -> dict:
    """Build model-independent symmetric representative with fail-closed audit."""
    aligned, alignments, info = ordered_aligned_components(model, ordered, source)
    independent, monomials = canonical_polynomial(aligned)
    proof = polynomial_identity(aligned, independent)
    _require(proof['preserved_to_numerical_precision'],
             'Symmetric representative changed source polynomial')
    dim = scalar_basis(model).total_dimension
    basis = scalar_basis(model)
    return {
        'format':generalt3wilsonpolynomialbatch__FORMAT, 'model':model, 'status':STATUS,
        'mu_F_gev':info['mu_F_gev'],
        'real_scalar_dimension':dim,
        'scalar_field_offsets_one_based':dict(basis.offsets),
        'scalar_field_complex_dimensions':dict(basis.dimensions),
        'scalar_real_fields':sorted(basis.real_fields),
        'source_PL_term_count':len(alignments),
        'source_ordered_component_count':info['ordered_real_component_count'],
        'nonzero_aligned_flavour_coordinate_count':len(aligned),
        'independent_symmetric_coordinate_count':len(independent),
        'lepton_flavour_alignments':alignments,
        'flavour_permutation_histogram':{
            '[0,1]':sum(a['flavour_axis_permutation_for_lepton_order']==[0,1] for a in alignments),
            '[1,0]':sum(a['flavour_axis_permutation_for_lepton_order']==[1,0] for a in alignments),
        },
        'polynomial_identity':proof,
        'formal_polynomial_convention':'sum C[i,p,j,q,a,b]*psi[i,p]*psi[j,q]*phi[a]*phi[b]',
        'independent_coefficient_convention':'Each entry is one fully symmetric tensor coordinate; reconstruct all orbit members with equal coefficient',
        'independent_symmetric_coordinates':encode_independent_tensor(independent,dim),
        'overall_matchete_spinor_normalization_certified':False,
        'matchete_fierz_eom_mapping_certified':False,
        'physical_master_rge_basis_identification_certified':False,
        'physical_three_family_eft1_gamma_constructed':False,
        'eft1_wilson_running_performed':False,
        'physical_sequential_c5_certified':False,
    }


def master_weinberg_polynomial_check() -> dict:
    """An independent internal master convention check, not a Matchete check."""
    import sympy as sp
    from RGE.running.intermediate.tensors.SMTensorBasis import (
        build_sm_eft,
        weinberg_polynomial,
        build_weinberg_wilson_tensor,
    )
    scalar, fermion = build_sm_eft()
    original, psi, phi = weinberg_polynomial(scalar, fermion, sp.S.One)
    tensor = build_weinberg_wilson_tensor(scalar, fermion, sp.S.One)
    restored = sum((z*psi[i]*psi[j]*phi[a]*phi[b]
                    for (i,j,a,b),z in tensor.items()), sp.S.Zero)
    residual = sp.expand(original - restored)
    _require(sp.simplify(residual) == 0, 'Master Weinberg tensor normalization changed')
    return {
        'master_weinberg_polynomial_residual':'0',
        'reconstruction_without_additional_polynomial_factor':True,
        'matchete_to_master_operator_normalization_certified':False,
    }
