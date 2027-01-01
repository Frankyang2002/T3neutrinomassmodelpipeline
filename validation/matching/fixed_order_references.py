"""Independent validation calculations: fixed order references.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _v59_sys
checkt3all16signedbaselineportal__doc = 'Audit the signed archived baseline Higgs-portal topology in all 16 models.'



import argparse
import json

def cubic_blocks(*args, **kwargs):
    from validation.matching.fermion.FiniteCorrections import cubic_blocks as source
    return source(*args, **kwargs)


def mass_basis(*args, **kwargs):
    from validation.matching.fermion.FiniteCorrections import mass_basis as source
    return source(*args, **kwargs)

from collections import Counter
from itertools import permutations
from pathlib import Path

import numpy as np
import sympy as sp

from validation.matching.scalar.adapter import ALL_MODELS
from validation.rge.background.contracts import generalbatch1api__read_json as read_json
from validation.matching.NativeExpressionChecks import _direct_uv_integrals, split_matchete_sum
from Numerical.matching.ScalarMatching import b0bar, project_master
from validation.rge.wilson.basis import symmetrize
from Numerical.interfaces.OperatorBasis import REPRESENTATIONS, RealScalarBasis, project_ordered_term
from Numerical.running.WilsonBeta import Couplings, master_beta
from RGE.running.intermediate.tensors.QuarticTensorAdapter import build_eft1_quartic_tensor
from validation.matching.fermion.bc_majorana_llss import LEPTON
from validation.matching.fermion.bc_majorana_llss import COUPLING
from validation.matching.fermion.bc_majorana_llss import EPSILON
from validation.matching.fermion.bc_majorana_llss import HBAR
from validation.matching.fermion.bc_majorana_llss import INDEX
from validation.matching.fermion.bc_majorana_llss import ROOT
from validation.matching.fermion.bc_majorana_llss import insist
from validation.matching.fermion.bc_majorana_llss import relative
from validation.matching.fermion.bc_majorana_llss import select_part
from validation.matching.fermion.bc_majorana_llss import sha
from validation.matching.fermion.bc_majorana_llss import stripped

MASSES = np.array([101000.0, 112000.0, 130000.0])
SCALAR_SQUARES = np.array([930.0, 1250.0]) ** 2
MU_F, MU_S = 100000.0, 1400.0
PORTAL = 0.21 + 0.13j
TOL = 1e-10


def original_basis(model):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    return RealScalarBasis(
        model, {"H": 2, "NewScalar1": d1, "NewScalar2": d2}, frozenset(),
        {"H": 1, "NewScalar1": 5, "NewScalar2": 5 + 2 * d1}, 4 + 2 * (d1 + d2),
    )


def select_rows(path, scalar_names):
    return [row for row in split_matchete_sum(path.read_text(encoding="utf-8-sig"))
            if "GammaCC" in row and row.count("Field[l, Fermion,") == 2
            and sum(row.count(f"Field[{s}, Scalar") for s in scalar_names) == 2]


def tensor(row, registry, basis, values, part, *, insertion_name="lambdaT3", insertion_value=PORTAL):
    """Project a tree or two-Yukawa one-loop monomial in the archive basis."""
    from validation.matching.fermion.RunT3GeneralFThresholdBatch import registry
    chirality = "PL" if "Proj[-1]" in row else "PR"
    insist(row.count("Proj[-1]") + row.count("Proj[1]") == 1, "Unexpected Lorentz operator")
    canonical = stripped(row)
    external = list(map(int, LEPTON.findall(canonical)))
    insist(set(external) == {1, 2}, "Missing distinct external flavours")
    seen = {}
    insertion = 1.0
    couplings = COUPLING.findall(canonical)
    names = Counter(name for _, name, _ in couplings)
    if part != "tree" and insertion_name == "lambdaT3":
        insist(names == {"y1": 1, "y2": 1, "MF": 1, "lambdaT3": 1},
               f"Unexpected hard LLHH couplings {names}")
    else:
        # Majorana exchange permits y1-y1 and y2-y2 as well as y1-y2.
        has_insertion = int(part != "tree")
        insist(names["MF"] == 1 and names["y1"] + names["y2"] == 2
               and names[insertion_name] == has_insertion and len(couplings) == 3 + has_insertion,
               f"Unexpected LLSS couplings {names}")
    for bar, name, labels in couplings:
        if name in values:
            inds = INDEX.findall(labels)
            insist(bool(bar) == (chirality == "PL") and len(inds) == 2 and
                   inds[0][1] == "Flavor" and inds[1] == ("1", "NFlavor"),
                   "Unexpected Yukawa conjugation or mass index")
            seen[int(inds[0][0])] = values[name].conj() if bar else values[name]
        elif name == insertion_name:
            insist(not labels, "Unexpected insertion flavour labels")
            insertion = insertion_value.conjugate() if bar else insertion_value
        else:
            insist(not labels and not bar, "Expected one symbolic archive mass")
    insist(set(seen) == {1, 2}, "Incomplete LLSS/LLHH flavour factor")
    insist(canonical.count("hbar") == int(part != "tree"), "Unexpected loop order")
    source = COUPLING.sub("1", canonical).replace("hbar*", "")
    operator = {
        "operator_template_unit_flavor_inputform": source,
        "source_index": 0,
        "ordered_flavour_matrix_gev_inv": {
            "real": np.ones((3, 3)).tolist(),
            "imag": np.zeros((3, 3)).tolist(),
        },
    }
    geom = project_ordered_term(operator, registry, basis.model, component_basis=basis)
    group = np.zeros((2, 2, basis.total_dimension, basis.total_dimension), complex)
    for item in geom["components"]:
        i, j = (k - 1 for k in item["lepton_su2"])
        a, b = (k - 1 for k in item["scalar_real"])
        val = item["ordered_flavour_coefficient_gev_inv"]
        group[i, j, a, b] += complex(val["real"][0][0], val["imag"][0][0])
    flavour = np.einsum("pr,qr->rpq", seen[external[0]], seen[external[1]])
    out = np.einsum("rpq,ijab->rpiqjab", flavour, group).reshape(
        len(MASSES), 6, 6, basis.total_dimension, basis.total_dimension
    )
    return chirality, insertion * np.stack([symmetrize(c) for c in out])


def portal_tensor(seed, d1, d2):
    rows = [row for row in seed["ScalarQuarticTerms"]
            if "Coupling[lambdaT3," in row["TermInputForm"]]
    insist(len(rows) == 2, "Expected native portal and its Hermitian conjugate")
    return quartic_tensor(seed, rows, d1, d2, "lambdaT3", PORTAL)


def quartic_tensor(seed, rows, d1, d2, name, coupling):
    """Convert one potential direction to the symmetric real quartic tensor."""
    sparse = build_eft1_quartic_tensor({**seed, "ScalarQuarticTerms": rows}, d_s1=d1, d_s2=d2)
    size = 4 + 2 * (d1 + d2)
    q = np.zeros((size,) * 4)
    for key, v in sparse.nonzero_items():
        value = complex(v.subs(sp.Symbol(name), coupling))
        insist(abs(value.imag) < TOL, "Potential is not real")
        for idx in set(permutations(i - 1 for i in key)):
            q[idx] = value.real
    return q


def matrix(a):
    master = a.reshape(3, 2, 3, 2, 4, 4).transpose(0, 2, 1, 3, 4, 5)
    return project_master(master, tolerance=TOL)[0]


def encode(a):
    return {"real": a.real.tolist(), "imag": a.imag.tolist()}


def archived_data_dir(model):
    family, alpha = model.split("_")
    alpha = int(alpha)
    signed_alpha = f"{'m' if alpha < 0 else 'p'}{abs(alpha)}"
    return ROOT / "output/full16_symbolic" / f"T3_{family}_alpha_{signed_alpha}" / "data"


def model_audit(model, values):
    from validation.matching.fermion.RunT3GeneralFThresholdBatch import registry
    path = archived_data_dir(model)
    tree_path = path / "eft1_after_F_tree_inputform.txt"
    loop_path = path / "eft1_after_F_one_loop_inputform.txt"
    wilson_seed = path / "eft1_after_F_wilson_seed.json"
    quartic_seed = path / "eft1_after_F_scalar_quartic_seed.json"
    wilson, quartic = read_json(wilson_seed), read_json(quartic_seed)
    for source in (wilson, quartic):
        insist(source["IntegratedFields"] == ["F"] and source["ActiveHeavyFields"] == ["S1", "S2"],
               "Unexpected EFT stage")
    registry = {record["Name"]: record for record in quartic["CGRegistry"]}
    registry.update({record["Name"]: record for record in wilson["CGRegistry"]})
    registry.setdefault(EPSILON["Name"], EPSILON)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    basis = original_basis(model)
    q_full = portal_tensor(quartic, d1, d2)
    q = q_full[:4, :4, 4:, 4:]

    tree_terms = select_rows(tree_path, ("NewScalar1", "NewScalar2"))
    hard_terms = select_rows(loop_path, ("H",))
    parts = ("constant", "pole", "log")
    hard_inventory = Counter(("PL" if "Proj[-1]" in r else "PR", select_part(r)) for r in hard_terms)
    insist(hard_inventory == {(c, p): 1 for c in ("PL", "PR") for p in parts},
           "Unexpected LLHH one-loop source inventory")
    tree = {}
    hard = {}
    for row in tree_terms:
        chi, val = tensor(row, list(registry.values()), basis, values, "tree")
        tree[chi] = tree.get(chi, 0.0) + val
    for row in hard_terms:
        part = select_part(row)
        chi, val = tensor(row, list(registry.values()), basis, values, part)
        hard[chi, part] = val[:, :, :, :4, :4]
    checks = {
        "tree_PL_PR": relative(tree["PL"], tree["PR"].conj()),
        "hard_PL_PR": max(relative(hard["PL", part], hard["PR", part].conj()) for part in parts),
        "hard_finite_equals_pole_and_log": max(
            relative(hard["PL", "constant"], hard["PL", part]) for part in ("pole", "log")
        ),
    }
    tree_by_f = tree["PL"][:, :, :, 4:, 4:]
    per_f = 0.5 * np.einsum("rijab,ABab->rijAB", tree_by_f, q)
    hard_by_f = hard["PL", "constant"]
    checks["hard_archive_vs_half_portal_contraction"] = relative(per_f, hard_by_f)
    tree_wilson = np.einsum("rijab,r->ijab", tree["PL"], 1/MASSES)
    zero_y = np.zeros((6, 6, basis.total_dimension))
    beta_hh = master_beta(tree_wilson, Couplings(zero_y, q_full, ()))["scalar_pair"][:, :, :4, :4]
    checks["EFT1_log_vs_portal_contraction"] = relative(
        beta_hh, 2 * np.einsum("rijAB,r->ijAB", per_f, 1 / MASSES)
    )

    species = np.repeat(np.arange(2), (2 * d1, 2 * d2))
    radial = np.array([[[_direct_uv_integrals(a, b, m) for b in SCALAR_SQUARES]
                        for a in SCALAR_SQUARES] for m in MASSES])
    radial = radial[:, species[:, None], species[None, :], :]
    exact, direct = (
        -0.5 * HBAR * np.einsum("rijab,ABab,rab->ijAB", tree_by_f, q, radial[..., i], optimize=True)
        for i in (0, 1)
    )

    def assemble(mu_f, mu_s):
        hard_mass_weight = (1 + 2 * np.log(mu_f / MASSES)) / MASSES
        f = HBAR * np.einsum("rijAB,r->ijAB", hard_by_f, hard_mass_weight)
        mixing = HBAR * beta_hh * np.log(mu_s / mu_f)
        b = np.array([[b0bar(a, c, mu_s) for c in SCALAR_SQUARES] for a in SCALAR_SQUARES])
        soft = -0.5 * HBAR * np.einsum(
            "ijab,ABab,ab->ijAB", tree_wilson[:, :, 4:, 4:], q, b[species[:, None], species[None, :]]
        )
        return f, mixing, soft

    f, log, soft = assemble(MU_F, MU_S)
    sequential = f + log + soft
    checks["sequential_vs_UV_radial_leading_power"] = relative(sequential, direct)
    checks["fermion_matching_scale_variation"] = relative(sum(assemble(0.91 * MU_F, MU_S)), sequential)
    checks["scalar_matching_scale_variation"] = relative(sum(assemble(MU_F, 1.33 * MU_S)), sequential)
    c5 = {name: encode(matrix(x)) for name,x in (
        ("F_hard", f), ("EFT1_log", log), ("S_finite", soft), ("strict", sequential),
        ("UV_radial_leading_power", direct), ("UV_radial_exact", exact),
    )}
    insist(max(checks.values()) < TOL, f"{model}: signed portal checks failed {checks}")
    return {
        "checks": checks,
        "baseline_tree_terms": len(tree_terms),
        "hard_LLHH_Laurent_terms": len(hard_terms),
        "exact_vs_leading_power": relative(exact, direct),
        "C5_GeVinv": c5,
        "source_sha256": {p.name: sha(p) for p in (tree_path, loop_path, wilson_seed, quartic_seed)},
    }


def checkt3all16signedbaselineportal__main():
    parser = argparse.ArgumentParser(description=checkt3all16signedbaselineportal__doc)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    values = {
        name: 0.15 * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        for name in ("y1", "y2")
    }
    results = {}
    for model in ALL_MODELS:
        row = model_audit(model, values)
        results[model] = row
        print(f"{model}: hard identity {row['checks']['hard_archive_vs_half_portal_contraction']:.3e}; "
              f"strict vs UV radial {row['checks']['sequential_vs_UV_radial_leading_power']:.3e}")
    report = {
        "status": "All16ArchivedSignedHiggsPortalPassed",
        "models": results,
        "scope": "Archived baseline Higgs-portal topology in original complex-scalar coordinates. "
                 "The split fermion masses are applied to the unique shared flavour label in the "
                 "two-Yukawa monomial. The direct radial integral uses the same source group tensor "
                 "as the matched tree exchange; the independent signed hard reference is the archived LLHH operator.",
        "probe": {
            "fermion_masses_GeV": MASSES.tolist(),
            "scalar_masses_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
            "mu_F_GeV": MU_F,
            "mu_S_GeV": MU_S,
            "scalar_bilinears_GeV2": 0.0,
            "lambdaT3": {"real": PORTAL.real, "imag": PORTAL.imag},
            "yukawa_matrices": {name: encode(value) for name, value in values.items()},
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")




# fixed_order_references original reference

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from validation.matching.NativeCoefficients import ROOT as run_generalt3_referencec5_ROOT
from validation.matching.NativeCoefficients import DEFAULT_SOURCE
from validation.matching.NativeCoefficients import DEFAULT_PARAMETERS
from validation.matching.NativeCoefficients import MODELS
from validation.matching.NativeCoefficients import REFERENCE_FORMAT
from validation.matching.NativeCoefficients import REFERENCE_STATUS
from validation.matching.NativeCoefficients import fail
from validation.matching.NativeCoefficients import read_json as run_generalt3_referencec5_read_json
from validation.matching.NativeCoefficients import numerical_model
from functools import partial
from itertools import permutations
from validation.matching.scalar.benchmark_inputs import _native_self_mass_block
from validation.matching.scalar.benchmark_inputs import _self_rotation
from validation.matching.NativeExpressionChecks import _direct_uv_integrals
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.ScalarMatching import mass_eigenbasis
from Numerical.matching.ScalarMatching import scalar_gauge_ward_residuals
from validation.rge.wilson.basis import symmetrize
from validation.rge.background.ScalarTensorReference import decode_3
from validation.rge.background.ContinuousScalarReference import gauge_tensors
from Numerical.interfaces.OperatorBasis import scalar_basis















runt3_all16_general_fixed_order_read_json = read_json


from validation.matching.fermion.bc_majorana_llss import parse_term
from validation.matching.fermion.bc_majorana_llss import project
from validation.conventions.group_theory.quartic_basis_algebra import exact
from Numerical.matching.mass_basis.ScalarMassBasis import MixedDoubletMassBasis
from validation.matching.NativeCoefficients import ROOT as run_generalt3_frozen_scalarc5_ROOT
from validation.matching.NativeCoefficients import ALIGNED_FORMAT
from validation.matching.NativeCoefficients import ALIGNED_STATUS
from validation.matching.NativeCoefficients import read_json as run_generalt3_frozen_scalarc5_read_json

# RunGeneralT3ReferenceC5 reference
run_generalt3_referencec5_MANIFEST = run_generalt3_referencec5_ROOT / 'configs/benchmarks/benchmark_manifest.json'
DEFAULT_OUTPUT = run_generalt3_referencec5_ROOT / 'output/general_t3_numerical_c5_reference_transfer'
run_generalt3_referencec5_REFERENCE_ID = {
    'B_-1': ('T3_dS1_2_dS2_2_dF_1_alpha_m1', (2, 2, 1, -1)),
    'C_-1': ('T3_dS1_2_dS2_2_dF_3_alpha_m1', (2, 2, 3, -1)),
}
STATUS = REFERENCE_STATUS
REQUIRED_ZERO_QUARTICS = {
    'lambdaHHdagS2S2': 'lambdaT3ExtraQ020020I1',
    'lambdaHHdagS1barS1bar': 'lambdaT3ExtraQ020200I1',
}


def _matrix(data: dict, label: str, n: int = 3) -> list[list[dict]]:
    if not isinstance(data, dict) or set(data) != {'real', 'imag'}:
        fail(label+': expected complex real/imag 3x3 matrix')
    a=np.asarray(data['real'],dtype=float)
    b=np.asarray(data['imag'],dtype=float)
    if a.shape != (n,n) or b.shape != (n,n) or not (np.isfinite(a).all() and np.isfinite(b).all()):
        fail(label+': expected finite complex 3x3 matrix')
    return [[{'real':float(a[i,j]),'imag':float(b[i,j])} for j in range(n)] for i in range(n)]


def _diagonal_mass(data: dict) -> list[float]:
    if not isinstance(data,dict) or set(data)!={'real','imag'}:
        fail('reference MF must be a complex 3x3 diagonal matrix')
    a=np.asarray(data['real'],dtype=float)
    b=np.asarray(data['imag'],dtype=float)
    if a.shape!=(3,3) or b.shape!=(3,3) or not np.isfinite(a).all() or not np.isfinite(b).all():
        fail('invalid 3x3 frozen reference MF')
    if np.max(np.abs(b))>1e-12 or np.max(np.abs(a-np.diag(np.diag(a))))>1e-12:
        fail('reference fermion MF must be diagonal and real (no silent rotation)')
    masses=np.diag(a)
    if np.min(masses)<=0:fail('reference fermion MF must be positive')
    return masses.tolist()


def run_generalt3_referencec5_make_transfer(model: str, manifest: dict, frozen_path: Path, params_path: Path) -> dict:
    if model not in run_generalt3_referencec5_REFERENCE_ID:fail('unsupported frozen reference transfer model')
    model_id, dimensions=run_generalt3_referencec5_REFERENCE_ID[model]
    rows=manifest.get('models')
    if not isinstance(rows,list) or len(rows)!=16:fail('expected frozen 16-model reference manifest')
    matches=[row for row in rows if row.get('model')==model_id]
    if len(matches)!=1:fail(f'{model}: missing or duplicated frozen manifest model')
    row=matches[0]
    expected_path=Path('configs/benchmarks')/(model_id+'.json')
    if row.get('config_path')!=expected_path.as_posix():fail('unexpected frozen reference config path')
    if not isinstance(row.get('sha256'),str) or len(row['sha256'])!=64:
        fail('missing reference SHA256')
    if sha256(frozen_path.read_bytes()).hexdigest()!=row['sha256']:
        fail(f'{model}: frozen reference hash changed; refuse mismatched inputs')
    frozen=run_generalt3_referencec5_read_json(frozen_path)
    r=frozen.get('representation')
    if not isinstance(r,dict) or tuple(r.get(x) for x in ('d_s1','d_s2','d_f','alpha'))!=dimensions or r.get('shared_scalar') is not False:
        fail('incorrect model representation in frozen reference')
    if frozen.get('benchmark_search',{}).get('enabled') is not False or frozen.get('sensitivity',{}).get('enabled') is not False:
        fail('reference unexpectedly enables a fit or scan')
    orig=frozen.get('base_state',{}).get('ordinary')
    if not isinstance(orig,dict):fail('reference missing original couplings')
    yuk1=_matrix(orig.get('y1'),'frozen y1')
    yuk2=_matrix(orig.get('y2'),'frozen y2')
    fermion_masses=_diagonal_mass(orig.get('MF'))
    topology=orig.get('lambdaT3')
    if not isinstance(topology,dict) or set(topology)!={'real','imag'}:
        fail('missing reference lambdaT3 complex input')
    try:
        topology_real=float(topology['real']); topology_imag=float(topology['imag'])
    except (TypeError,ValueError):fail('invalid reference lambdaT3')
    if not np.isfinite([topology_real,topology_imag]).all():fail('nonfinite reference topology coupling')
    quartics={'lambdaT3':{'real':topology_real,'imag':topology_imag}}
    for freeze,matchete in REQUIRED_ZERO_QUARTICS.items():
        raw=orig.get(freeze)
        if not isinstance(raw,dict) or set(raw)!={'real','imag'}:
            fail(f'reference missing complex quartic {freeze}')
        if complex(float(raw['real']),float(raw['imag']))!=0:
            fail(f'{freeze} is nonzero: Matchete/RGBeta normalization not certified')
        quartics[matchete]={'real':0.,'imag':0.}
    params=run_generalt3_referencec5_read_json(params_path)
    if params.get('model')!=model or not params.get('verified_eight_real_mode_hessian'):
        fail('experimental mass-basis parameters missing/mismatched')
    a=params.get('original_mass_squared_A_gev2',{})
    try:
        m2=np.asarray(a['real'],dtype=float)
        m2imag=np.asarray(a['imag'],dtype=float)
        ref2=np.array([float(orig['mS1Sq']),float(orig['mS2Sq'])])
    except (KeyError,ValueError,TypeError):fail('missing reference/mass-basis scalar masses')
    if m2.shape!=(2,2) or m2imag.shape!=(2,2) or ref2.shape!=(2,) or not np.isfinite(ref2).all() or not np.isfinite(m2).all():
        fail('invalid scalar squared masses')
    diff=(m2.diagonal()-ref2)
    v=float(frozen.get('numerical',{}).get('vev_gev',0))
    if not np.isfinite(v) or v<=0:fail('frozen reference missing valid vev')
    return {
        'format':REFERENCE_FORMAT,
        'benchmark_label':'hybrid_fitted_reference_yukawas_on_experimental_mass_basis',
        'reference_transfer_only':True,
        'mass_basis_compatible_with_frozen_reference':False,
        'physical_input_certified':False,
        'sequential_EFT1':False,
        'fermion_masses_gev':fermion_masses,
        'vev_gev':v,
        'y1':yuk1,'y2':yuk2,'quartics':quartics,
        'reference_provenance':{
            'frozen_config_path':expected_path.as_posix(),
            'frozen_sha256':row['sha256'],
            'original_reference_mS1Sq_gev2':float(ref2[0]),
            'original_reference_mS2Sq_gev2':float(ref2[1]),
            'experimental_mass_basis_original_A_diagonal_gev2':m2.diagonal().tolist(),
            'mass_squared_difference_gev2':diff.tolist(),
            'mass_squared_relative_difference':[float(diff[i]/ref2[i]) for i in range(2)],
            'frozen_yukawa_scale':'saved base_state values; no RG running applied',
            'matchete_extra_couplings_set_zero_only_because_frozen_inputs_are_zero':True,
            'matchete_rgbeta_nonzero_coupling_map_certified':False,
            'reproduces_original_fit':False,
        },
    }


def run_generalt3_referencec5_run_model(model: str, manifest_path: Path, benchmark_dir: Path,
              source_dir: Path, parameters_dir: Path, output_dir: Path):
    manifest=run_generalt3_referencec5_read_json(manifest_path)
    slug=run_generalt3_referencec5_REFERENCE_ID[model][0]
    reference_path=benchmark_dir/(slug+'.json')
    params_path=parameters_dir/(MODELS[model]+'_final_parameters.json')
    config=run_generalt3_referencec5_make_transfer(model,manifest,reference_path,params_path)
    result,dest=numerical_model(model,config,source_dir,parameters_dir,output_dir)
    if (result.get('n_fermion_flavours')!=3 or result.get('physical_c5_certified') is not False or
        result.get('status')!=STATUS):
        fail('unexpected transfer result flags')
    return result,dest


def run_generalt3_referencec5_main():
    parser=argparse.ArgumentParser(description='Transfer frozen fitted-reference Yukawas to the verified X/Y mass-basis benchmark.\n\nThis is an explicitly HYBRID one-scale comparison: the frozen reference scalar\nmass parameters differ from the independent experimental eigenstate inputs.\nIt neither reproduces the original fitted oscillation spectrum nor performs\nfermion-first EFT1 matching. Nothing is written to the frozen reference files.\n\nRun from the repository root:\n    python -m validation.matching.fixed_order_references RunGeneralT3ReferenceC5 --all\n')
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--model',choices=tuple(run_generalt3_referencec5_REFERENCE_ID))
    group.add_argument('--all',action='store_true')
    parser.add_argument('--manifest',type=Path,default=run_generalt3_referencec5_MANIFEST)
    parser.add_argument('--benchmark-dir',type=Path,default=run_generalt3_referencec5_MANIFEST.parent)
    parser.add_argument('--source-dir',type=Path,default=DEFAULT_SOURCE)
    parser.add_argument('--parameters-dir',type=Path,default=DEFAULT_PARAMETERS)
    parser.add_argument('--output-dir',type=Path,default=DEFAULT_OUTPUT)
    args=parser.parse_args()
    items=[]
    for model in (tuple(run_generalt3_referencec5_REFERENCE_ID) if args.all else (args.model,)):
        result,dest=run_generalt3_referencec5_run_model(model,args.manifest,args.benchmark_dir,
                              args.source_dir,args.parameters_dir,args.output_dir)
        deviations=result['benchmark_config']['reference_provenance']['mass_squared_relative_difference']
        print(f'{model}: scalar source mismatch relative to frozen input: '
              f'[{deviations[0]:+.3%}, {deviations[1]:+.3%}] (squared masses)',flush=True)
        items.append({'model':model,'file':str(dest),'masses_eV':result['takagi_singular_values_eV_descending'],
                      'max_abs_entry_eV':result['max_abs_mnu_eV']})
        print(f'{model}: three-flavour HYBRID transfer; largest Takagi mass '
              f'{result["largest_takagi_mass_eV"]:.7g} eV; '
              f'masses={result["takagi_singular_values_eV_descending"]} eV; '
              'NOT the fitted reference result or EFT1 matching',flush=True)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    dest=args.output_dir/'summary_final.json'
    dest.write_text(json.dumps({'status':STATUS,'models':items,
        'same_scalar_inputs_as_frozen_fit':False,'physical_c5_certified':False,
        'sequential_EFT1_performed':False},indent=2)+'\n',encoding='utf-8')
    print('Summary:',dest)

# RunT3All16GeneralFixedOrder reference
runt3_all16_general_fixed_order_ROOT = Path(__file__).resolve().parents[2]
TENSORS = runt3_all16_general_fixed_order_ROOT / "output/parallel_t3/wilson/matchete_native_tensors.json"
runt3_all16_general_fixed_order_MANIFEST = runt3_all16_general_fixed_order_ROOT / "docs/general_scalar_trial_operator_manifest.json"
SELF_TREE = runt3_all16_general_fixed_order_ROOT / "output/general_observable/fermion_first_self_fix_v2"
SPECIES = ("H", "Hdag", "S1", "S1dag", "S2", "S2dag")
MIXED = {"B_-1", "C_-1"}
PROBE_SEED = 42
BASE_YUKAWA_SCALE = .15
EXTRA_YUKAWA_SCALE = .07
EXTRA_QUARTIC = .03+.02j
BILINEAR_FRACTION = .04+.03j


def field_maps(model):
    """Map interleaved real coordinates to each native complex scalar."""
    d1, d2, _ = REPRESENTATIONS[model[0]]
    n = 4 + 2*(d1 + d2)
    out = {}
    for name, dim, offset in zip(("H", "S1", "S2"), (2, d1, d2), (0, 4, 4 + 2*d1)):
        convert = np.zeros((dim, n), complex)
        indices = offset + 2*np.arange(dim)
        convert[np.arange(dim), indices] = 1 / np.sqrt(2)
        convert[np.arange(dim), indices+1] = 1j / np.sqrt(2)
        out[name], out[name+"dag"] = convert, convert.conj()
    return out


def action_tensor(record, maps, coupling):
    """Convert +coupling P + h.c. in L to the real fourth derivative of V."""
    names = tuple(record["species"])
    counts = tuple(names.count(name) for name in SPECIES)
    dims = tuple(maps[name].shape[0] for name in names)
    insist(len(names) == 4 and list(counts) == record["counts"] and list(dims) == record["dimensions"],
           "Unexpected ordering of native quartic axes")
    native = np.array([complex(exact(value)) for value in record["components"]]).reshape(dims)
    scale = -2 * coupling * complex(exact(record["potential_prefactor"]))
    raw = scale * np.einsum("ijkl,ia,jb,kc,ld->abcd", native, *(maps[name] for name in names), optimize=True)
    q = sum(raw.real.transpose(perm) for perm in permutations(range(4)))
    return q, native, scale


def scalar_mass(model, bilinear, maps):
    """Unbroken native Hessian with one optional complex holomorphic bilinear."""
    d1, d2, _ = REPRESENTATIONS[model[0]]
    base = np.diag(np.repeat(SCALAR_SQUARES, (2*d1, 2*d2)))
    if bilinear == 0:
        return base
    if model in MIXED:
        eps = np.array([[0., 1.], [-1., 0.]])
        kernel = maps["S1dag"][:, 4:].T @ eps @ maps["S2dag"][:, 4:]
        return base - 2*(bilinear*(kernel + kernel.T)).real
    which = 1 if model.endswith("_-2") else 0
    dim = (d1, d2)[which]
    start = 0 if which == 0 else 2*d1
    selection = slice(start, start+2*dim)
    interleave = _self_rotation(dim)
    base[selection, selection] = interleave @ _native_self_mass_block(dim, SCALAR_SQUARES[which], bilinear) @ interleave.T
    return base


def numerator(model, values, *, masses=MASSES):
    blocks, provenance = cubic_blocks(runt3_all16_general_fixed_order_ROOT, model, values)
    positive, _, _ = mass_basis(model, blocks, masses)
    by_flavour = positive.reshape(6, len(masses), -1, positive.shape[-1])
    pairs = np.einsum("prka,qrkb->rpqab", by_flavour, by_flavour, optimize=True)
    return .5 * np.stack([symmetrize(item) for item in pairs]), provenance


def split_tree_check(model, values, tree):
    """Compare the six additional Yukawa cases to the saved split-field operators."""
    from validation.matching.fermion.RunT3GeneralFThresholdBatch import group_projector, registry
    path = SELF_TREE / model.replace("+", "p").replace("-", "m") / "data/eft1_after_F_wilson_seed.json"
    seed = runt3_all16_general_fixed_order_read_json(path)
    d1, d2, _ = REPRESENTATIONS[model[0]]
    cgs = registry(seed["CGRegistry"])
    basis = scalar_basis(model)
    group = partial(group_projector, component_basis=basis)
    parsed = [parse_term(row["TermInputForm"], cgs, model, row["Index"], indexed=True, tree=True,
                         group_projector=group, yukawa_names=frozenset(values))
              for row in seed["TreeWilsonTerms"]]
    computed = project(parsed, values, MASSES, MU_F)
    rotation = np.eye(2*(d1+d2))
    section, dim = (slice(2*d1, None), d2) if model.endswith("_-2") else (slice(0, 2*d1), d1)
    rotation[section, section] = _self_rotation(dim)
    expected = rotation.T @ tree @ rotation
    return max(relative(expected, computed["PL", "tree"]),
               relative(expected.conj(), computed["PR", "tree"])), sha(path)


def loop_coefficients(tree, q, mass, *scales, masses=MASSES):
    """Compare sequential matching to a UV radial integral in the same scalar eigenbasis."""
    squared, rotation = mass_eigenbasis(mass)
    t = rotation.T @ tree @ rotation
    p = rotation.T @ q[:4, :4, 4:, 4:] @ rotation
    integral = np.array([[[_direct_uv_integrals(a, b, m) for b in squared] for a in squared]
                         for m in masses])
    fixed_tree = np.einsum("rijab,r->ijab", t, 1/masses)
    mixing = np.einsum("ijab,ABab->ijAB", fixed_tree, p)
    sequential = []
    for mu_f, mu_s in scales:
        b = np.array([[b0bar(a, c, mu_s) for c in squared] for a in squared])
        hard = .5*HBAR*np.einsum("rijab,ABab,r->ijAB", t, p, (1+2*np.log(mu_f/masses))/masses, optimize=True)
        log = HBAR*np.log(mu_s/mu_f)*mixing
        threshold = -.5*HBAR*np.einsum("ijab,ABab,ab->ijAB", fixed_tree, p, b, optimize=True)
        sequential.append(matrix(hard + log + threshold))
    uv_exact, uv_leading = (
        -.5*HBAR*np.einsum("rijab,ABab,rab->ijAB", t, p, kernel, optimize=True)
        for kernel in (integral[..., 0], integral[..., 1])
    )
    return sequential, matrix(uv_leading), matrix(uv_exact)


def check_bilinear_spectrum(model, mass, bilinear):
    d1, d2, _ = REPRESENTATIONS[model[0]]
    if model in MIXED:
        a, b = SCALAR_SQUARES
        split = np.sqrt((a-b)**2 + 4*abs(bilinear)**2)
        expected = np.repeat(((a+b-split)/2, (a+b+split)/2), 4)
    else:
        species = 1 if model.endswith("_-2") else 0
        dimensions = (d1, d2)
        centre = SCALAR_SQUARES[species]
        expected = np.r_[np.repeat(SCALAR_SQUARES[1-species], 2*dimensions[1-species]),
                         np.repeat([centre-2*abs(bilinear), centre+2*abs(bilinear)], dimensions[species])]
    return relative(mass_eigenbasis(mass)[0], np.sort(expected))


def probe_inputs(model, source, manifest):
    records = source["tensors"]
    expected = {
        f"lambdaT3ExtraQ{''.join(map(str, block['counts']))}I{index}"
        for block in manifest["extra_quartic_structures"]
        for index in range(1, block["invariants"]+1)
    }
    insist(len(records) == len(expected) and {entry["symbol"] for entry in records} == expected,
           f"{model}: quartic directions differ from the operator manifest")
    rng = np.random.default_rng(PROBE_SEED)
    y = {name: BASE_YUKAWA_SCALE*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))) for name in ("y1", "y2")}
    general_y = dict(y)
    bilinear_count = sum(block["invariants"] for block in manifest["quadratic_structures_not_enabled"])
    insist(bilinear_count in (0, 1), f"{model}: unexpected bilinear multiplicity")
    bilinear = BILINEAR_FRACTION*float(min(SCALAR_SQUARES)) if bilinear_count else 0.
    if bilinear_count and model not in MIXED:
        extra = "y2Conj" if model.endswith("_-2") else "y1Conj"
        general_y[extra] = EXTRA_YUKAWA_SCALE*(rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)))
    return records, y, general_y, bilinear, rng


def audit(model, source, manifest):
    from validation.matching.fermion.RunT3GeneralFThresholdBatch import ward_checks
    d1, d2, _ = REPRESENTATIONS[model[0]]
    maps = field_maps(model)
    records, y, general_y, bilinear, rng = probe_inputs(model, source, manifest)
    q_base = portal_tensor(runt3_all16_general_fixed_order_read_json(archived_data_dir(model) / "eft1_after_F_scalar_quartic_seed.json"), d1, d2)
    q = q_base.copy()
    m = scalar_mass(model, bilinear, maps)
    gauge = gauge_tensors(model)[0]
    direction = rng.normal(size=len(q))
    checks = {}
    directions = []
    for record in records:
        value, native, scale = action_tensor(record, maps, EXTRA_QUARTIC)
        q += value
        real_direction, _, _ = action_tensor(record, maps, 1.)
        imag_direction, _, _ = action_tensor(record, maps, 1j)
        directions.extend([real_direction.ravel(), imag_direction.ravel()])
        fields = [maps[s] @ direction for s in record["species"]]
        source_value = (scale*np.einsum("ijkl,i,j,k,l", native, *fields)).real
        real_value = np.einsum("abcd,a,b,c,d", value, direction, direction, direction, direction) / 24
        ward = max(scalar_gauge_ward_residuals(tensor, m, gauge)["quartic_invariance_relative"]
                   for tensor in (real_direction, imag_direction))
        checks[record["symbol"]] = max(ward, relative(real_value, source_value))
    independent_quartic_directions = int(np.linalg.matrix_rank(np.column_stack(directions))) if directions else 0
    insist(independent_quartic_directions == 2*len(records), f"{model}: rank of complex quartic directions changed")

    tree, provenance = numerator(model, general_y)
    mass_weighted = np.einsum("rijab,r->ijab", tree, 1/MASSES)
    checks["general_tree_gauge_Ward"] = ward_checks(
        model, {("PL", "tree"): mass_weighted}, components=("tree",))["tree"]
    checks["quadratic_gauge_Ward"] = scalar_gauge_ward_residuals(q, m, gauge)["mass_commutator_relative"]
    if bilinear:
        checks["complex_bilinear_spectrum"] = check_bilinear_spectrum(model, m, bilinear)
    if len(general_y) == 3:
        checks["extra_Yukawa_vs_native_tree"], provenance["split_tree_seed"] = split_tree_check(model, general_y, mass_weighted)
    (sequential, varied_f, varied_s), uv, exact_uv = loop_coefficients(
        tree, q, m, (MU_F, MU_S), (.91*MU_F, MU_S), (MU_F, 1.33*MU_S))
    checks["general_strict_vs_UV_leading"] = relative(sequential, uv)
    checks["general_fermion_scale_variation"] = relative(varied_f, uv)
    checks["general_scalar_scale_variation"] = relative(varied_s, uv)

    ordinary, _ = numerator(model, y)
    (reduced,), _, _ = loop_coefficients(ordinary, q_base, scalar_mass(model, 0, maps), (MU_F, MU_S))
    baseline_report = model_audit(model, y)
    saved = decode_3(baseline_report["C5_GeVinv"]["strict"])
    checks["zero_extensions_recovers_validated_baseline"] = relative(reduced, saved)
    insist(max(checks.values()) < TOL, f"{model}: fixed-order validation failed {checks}")
    return {
        "checks": checks,
        "extra_quartics": len(records),
        "extra_quartic_real_directions": independent_quartic_directions,
        "extra_quadratics": int(bool(bilinear)),
        "extra_Yukawas": sorted(set(general_y)-set(y)),
        "scalar_tree_masses_GeV": np.sqrt(mass_eigenbasis(m)[0]).tolist(),
        "strict_C5_GeVinv": encode(sequential),
        "general_C5_relative_shift_vs_baseline": relative(sequential, reduced),
        "UV_power_correction_vs_leading": relative(exact_uv, uv),
        "source_sha256": {**baseline_report["source_sha256"], **provenance},
    }


def runt3_all16_general_fixed_order_main():
    parser = argparse.ArgumentParser(description='Check the general T3 fixed-order Weinberg coefficient in native coordinates.')
    parser.add_argument("--model", choices=ALL_MODELS, action="append")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source, manifest = runt3_all16_general_fixed_order_read_json(TENSORS), runt3_all16_general_fixed_order_read_json(runt3_all16_general_fixed_order_MANIFEST)
    insist(source["format"] == "stage22-exact-tensors-v1" and source["source"] == "MatcheteInvariantTensors",
           "Expected the native quartic export")
    selected = args.model or ALL_MODELS
    reports, failed = {}, {}
    for model in dict.fromkeys(selected):
        try:
            row = audit(model, source["models"][model], manifest["models"][model])
            reports[model] = row
            print(f"{model}: max {max(row['checks'].values()):.3e}; "
                  f"general fixed-order C5 shift {100*row['general_C5_relative_shift_vs_baseline']:.6g}%", flush=True)
        except (OSError, ValueError, KeyError, RuntimeError) as error:
            failed[model] = str(error)
            print(f"{model}: FAILED {error}", flush=True)
    result = {
        "passed": len(reports), "failed": failed, "models": reports,
        "scope": "Strict leading one-loop C5 with additional native scalar and Yukawa directions. "
                 "The direct UV radial quadrature shares the component vertices with the sequential formula. "
                 "Finite general LLSS matching and coupled Wilson evolution are outside this check.",
        "probe": {"mu_F_GeV": MU_F, "mu_S_GeV": MU_S, "fermion_masses_GeV": MASSES.tolist(),
                  "scalar_masses_before_bilinear_GeV": np.sqrt(SCALAR_SQUARES).tolist(),
                  "yukawa_seed": PROBE_SEED, "baseline_yukawa_scale": BASE_YUKAWA_SCALE,
                  "extra_yukawa_scale": EXTRA_YUKAWA_SCALE, "lambdaT3": encode(np.asarray(PORTAL)),
                  "extra_quartic": encode(np.asarray(EXTRA_QUARTIC)),
                  "bilinear_over_lightest_baseline_scalar_mass_squared": encode(np.asarray(BILINEAR_FRACTION)),
                  "other_baseline_quartics": 0.},
        "source_sha256": {path.relative_to(runt3_all16_general_fixed_order_ROOT).as_posix(): sha(path) for path in (TENSORS, runt3_all16_general_fixed_order_MANIFEST)},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Report: {args.output}")
    return int(bool(failed))

# RunGeneralT3FrozenScalarC5 reference
run_generalt3_frozen_scalarc5_MANIFEST = run_generalt3_referencec5_MANIFEST
run_generalt3_frozen_scalarc5_REFERENCE_ID = run_generalt3_referencec5_REFERENCE_ID
run_generalt3_frozen_scalarc5_make_transfer = run_generalt3_referencec5_make_transfer

OUTPUT = run_generalt3_frozen_scalarc5_ROOT / 'output/general_t3_numerical_c5_frozen_scalar_scenario'


def build_scenario(model: str, manifest: dict, frozen_path: Path, params_path: Path,
                   mu2_gev2: complex, *, mixing_explicit_on_cli: bool = False):
    """Return immutable-reference Yukawas, actual frozen diagonals and a verified U.

    Frozen inputs do NOT contain a general quadratic mixing value. Consequently
    the zero-mixing default is a scenario, not a physical inference about mu2.
    """
    if model not in run_generalt3_frozen_scalarc5_REFERENCE_ID:
        fail('unsupported frozen reference model')
    old=run_generalt3_frozen_scalarc5_make_transfer(model,manifest,frozen_path,params_path)
    ordinary=run_generalt3_frozen_scalarc5_read_json(frozen_path).get('base_state',{}).get('ordinary',{})
    # Refuse to override any quadratic mixing input that appears in future files.
    if any(k in ordinary for k in ('mu2', 'muSq', 'mS12Sq', 'muS12Sq', 'scalarMixingSq')):
        fail('frozen reference now supplies a quadratic mixing; do not overwrite it with a scenario')
    original=old['reference_provenance']
    diagonals=[float(original['original_reference_mS1Sq_gev2']),
               float(original['original_reference_mS2Sq_gev2'])]
    try:mu2=complex(mu2_gev2)
    except (TypeError,ValueError) as exc:raise ValueError('invalid mu2') from exc
    if not np.isfinite([mu2.real,mu2.imag]).all():fail('nonfinite quadratic mixing')
    mass_basis=MixedDoubletMassBasis.build(model,*diagonals,mu2)
    if mass_basis.tachyonic or mass_basis.degenerate or float(np.min(mass_basis.eigenvalues_sq))<=0:
        fail('non-positive or degenerate physical eigenstate mass scenario')
    if (not np.allclose(np.diag(mass_basis.A).real,diagonals,rtol=0,atol=1e-8)
        or not np.allclose(mass_basis.U.conj().T@mass_basis.A@mass_basis.U,
                           np.diag(mass_basis.eigenvalues_sq),rtol=1e-11,atol=1e-8)):
        fail('frozen scalar-mass matrix consistency test failed')
    old.update({
        'format':ALIGNED_FORMAT,
        'benchmark_label':'frozen_reference_yukawa_and_scalar_diagonals_explicit_quadratic_mixing',
        'reference_transfer_only':False,
        'frozen_reference_scalar_diagonals':True,
        'quadratic_mixing_is_explicit_scenario':True,
        'mass_basis_compatible_with_frozen_reference':True,
        'physical_input_certified':False,
        'sequential_EFT1':False,
        'reference_provenance':{
            'frozen_config_path':original['frozen_config_path'],
            'frozen_sha256':original['frozen_sha256'],
            'frozen_scalar_diagonal_masses_squared_gev2':diagonals,
            'quadratic_mixing_mu2_gev2':{'real':float(mu2.real),'imag':float(mu2.imag)},
            'quadratic_mixing_source':('user_supplied_command_line_not_a_fitted_parameter'
                if mixing_explicit_on_cli else 'zero_by_explicit_default_scenario_not_in_fitted_reference'),
            'mass_basis_generated_by':'MixedDoubletMassBasis.build',
            'frozen_yukawas_are_saved_base_state_not_threshold_evolved':True,
            'reproduces_original_fit':False,
            'physical_EFT1_matching_performed':False,
            'nonzero_matchete_rgbeta_quartic_map_certified':False,
        },
    })
    return old,mass_basis


def run_generalt3_frozen_scalarc5_run_model(model: str, manifest_path: Path, benchmark_dir: Path,
              source_dir: Path, parameters_dir: Path, output_dir: Path,
              mu2_gev2: complex, *, mixing_explicit_on_cli: bool=False):
    manifest=run_generalt3_frozen_scalarc5_read_json(manifest_path)
    frozen_id=run_generalt3_frozen_scalarc5_REFERENCE_ID[model][0]
    frozen_path=benchmark_dir/(frozen_id+'.json')
    params_path=parameters_dir/(MODELS[model]+'_final_parameters.json')
    config,basis=build_scenario(model,manifest,frozen_path,params_path,mu2_gev2,
                                mixing_explicit_on_cli=mixing_explicit_on_cli)
    result,destination=numerical_model(model,config,source_dir,parameters_dir,
                                       output_dir,scalar_basis_override=basis)
    if (result.get('status')!=ALIGNED_STATUS or
        result.get('sequential_EFT1_performed') is not False or
        result.get('physical_c5_certified') is not False or
        result.get('frozen_scalar_aligned_one_scale_scenario') is not True or
        result.get('source_mass_parameters_used_as_numeric_scalar_input') is not False):
        fail('scalar-aligned result incorrectly claims certified matching')
    return result,destination


def run_generalt3_frozen_scalarc5_main():
    parser=argparse.ArgumentParser(description='Direct one-scale C5 with frozen scalar diagonals and an explicit quadratic-mixing scenario.\n\nBy default, mu2=0 is an ASSUMPTION, not a value from fitted_reference.\nReuses the already extracted Matchete symbolic coefficient; does NOT run new\nMatchete matching, EFT1 running, or reproduce the fitted oscillation results.\n\n    python -m validation.matching.fixed_order_references RunGeneralT3FrozenScalarC5 --all\n    python -m validation.matching.fixed_order_references RunGeneralT3FrozenScalarC5 --model B_-1 --mu2-real-gev2 10000\n')
    select=parser.add_mutually_exclusive_group(required=True)
    select.add_argument('--all',action='store_true')
    select.add_argument('--model',choices=tuple(run_generalt3_frozen_scalarc5_REFERENCE_ID))
    parser.add_argument('--mu2-real-gev2',type=float,default=None)
    parser.add_argument('--mu2-imag-gev2',type=float,default=None)
    parser.add_argument('--manifest',type=Path,default=run_generalt3_frozen_scalarc5_MANIFEST)
    parser.add_argument('--benchmark-dir',type=Path,default=run_generalt3_frozen_scalarc5_MANIFEST.parent)
    parser.add_argument('--source-dir',type=Path,default=DEFAULT_SOURCE)
    parser.add_argument('--parameters-dir',type=Path,default=DEFAULT_PARAMETERS)
    parser.add_argument('--output-dir',type=Path,default=OUTPUT)
    args=parser.parse_args()
    cli_mix=args.mu2_real_gev2 is not None or args.mu2_imag_gev2 is not None
    mu2=complex(args.mu2_real_gev2 or 0.0,args.mu2_imag_gev2 or 0.0)
    records=[]
    for model in (tuple(run_generalt3_frozen_scalarc5_REFERENCE_ID) if args.all else (args.model,)):
        result,path=run_generalt3_frozen_scalarc5_run_model(model,args.manifest,args.benchmark_dir,
            args.source_dir,args.parameters_dir,args.output_dir,mu2,
            mixing_explicit_on_cli=cli_mix)
        records.append({'model':model,'output':str(path),
            'takagi_masses_eV_descending':result['takagi_singular_values_eV_descending'],
            'scalar_masses_gev':result['scalar_masses_gev']})
        print(f'{model}: frozen scalar diagonals, mu2={mu2} GeV^2; '
              f'eigenstate masses {result["scalar_masses_gev"]} GeV; '
              f'largest one-scale Takagi mass {result["largest_takagi_mass_eV"]:.8g} eV; '
              'NOT sequential EFT1 or a reproduced oscillation fit',flush=True)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    summary=args.output_dir/'summary_final.json'
    summary.write_text(json.dumps({
        'status':ALIGNED_STATUS,
        'quadratic_mixing_mu2_gev2':{'real':mu2.real,'imag':mu2.imag},
        'quadratic_mixing_input_kind':('explicit_command_line_scenario' if cli_mix else 'explicit_default_zero_scenario'),
        'frozen_scalar_diagonal_masses_used':True,
        'physical_c5_certified':False,
        'sequential_EFT1_performed':False,
        'reproduces_original_fitted_result':False,
        'models':records,
    },indent=2)+'\n',encoding='utf-8')
    print('Summary:',summary)


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunGeneralT3ReferenceC5', 'RunT3All16GeneralFixedOrder', 'RunGeneralT3FrozenScalarC5')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.fixed_order_references <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunGeneralT3ReferenceC5':
        run_generalt3_referencec5_main()
    elif check == 'RunT3All16GeneralFixedOrder':
        raise SystemExit(runt3_all16_general_fixed_order_main())
    elif check == 'RunGeneralT3FrozenScalarC5':
        run_generalt3_frozen_scalarc5_main()
    return 0



def _v59_entry_CheckT3All16SignedBaselinePortal():
    checkt3all16signedbaselineportal__main()


if __name__ == "__main__":
    raise SystemExit(main())

