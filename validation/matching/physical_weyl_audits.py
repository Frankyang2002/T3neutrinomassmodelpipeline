"""Independent validation calculations: physical weyl audits.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[2]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
import sympy as sp
from validation.conventions.spinor.raw_llhh import _close_square
from validation.conventions.spinor.spinors import G
from validation.conventions.spinor.spinors import wedge
from datetime import datetime
from datetime import timezone
import hashlib
import subprocess
import sys
import traceback
import numpy as np
from validation.conventions.physical_normalisation.b1_matchete_weyl import B1Error
from validation.conventions.physical_normalisation.b1_matchete_weyl import model_specs
from validation.conventions.physical_normalisation.b1_matchete_weyl import complex_array
from validation.conventions.physical_normalisation.b1_matchete_weyl import construct_components
from validation.conventions.physical_normalisation.b1_matchete_weyl import four_spinor_witness
from validation.conventions.physical_normalisation.b1_matchete_weyl import spurion_charge
from validation.conventions.physical_normalisation.b1_matchete_weyl import relative
from validation.conventions.physical_normalisation.b1_matchete_weyl import require as run_physicalb1_weyl_audit_require
from validation.conventions.physical_normalisation.b1_matchete_weyl import encode
from validation.conventions.physical_normalisation.b1_native_action_contract import ActionContractError
from validation.conventions.physical_normalisation.b1_native_action_contract import require as run_physicalb1_native_coefficient_audit_require
from validation.conventions.physical_normalisation.b1_native_action_contract import verify_record

# CheckT3A4DiracWeyl reference
CHAINS = {
    "y1": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],NewFermion",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[NewFermion]]",
    },
    "y2": {
        "PL": "Bar[NewFermion],DiracProduct[Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[Proj[1]],NewFermion",
    },
    "LLSS": {
        "PL": "Transp[l],DiracProduct[GammaCC,Proj[-1]],l",
        "PR": "Bar[l],DiracProduct[GammaCC,Proj[1]],Transp[Bar[l]]",
    },
}


def checkt3a4_dirac_weyl_require(ok, detail):
    if not ok:
        raise ValueError(detail)


def spin_chain(term):
    compact = "".join(term.split())
    checkt3a4_dirac_weyl_require(compact.count("NCM[") == 1, "Expected exactly one spin chain")
    start = compact.index("NCM[") + 3
    chain = compact[start + 1:_close_square(compact, start)]
    return re.sub(r"Field\[(l|NewFermion),Fermion,\{[^{}]*\},\{\}\]", r"\1", chain)


def read_prefactors(native):
    checkt3a4_dirac_weyl_require(native["format"] == "t3-a4-native-lorentz-tree-v1"
            and native["model"] == "A_-4" and native["uv_validated"] is True
            and native["only_integrated_multiplet"] == "F"
            and native["active_heavy_sector_scalars"] == ["S1", "S2"]
            and native["tree_eft_dimension"] == 5,
            "Expected validated A(-4) native tree output with only F removed")
    checkt3a4_dirac_weyl_require(native["native_cc_square_inputform"] == "-1"
            and native["native_cc_transpose_inputform"] == "-GammaCC",
            "Unexpected native charge-conjugation identities")
    for name, signatures in CHAINS.items():
        for chirality, expected in signatures.items():
            row = native["channels"][name][chirality]
            term, = row["terms_inputform"]
            checkt3a4_dirac_weyl_require(spin_chain(term) == expected and row["prefactors"] == [1],
                    f"Native {name} {chirality} spin chain or prefactor changed")
            text = "".join(term.split())
            for spurion in (("y1", "y2") if name == "LLSS" else (name,)):
                checkt3a4_dirac_weyl_require((f"Bar[Coupling[{spurion}," in text) == (chirality == "PL"),
                        f"Unexpected native {name} spurion chirality")
            if name == "LLSS":
                checkt3a4_dirac_weyl_require(re.search(r"\)/Coupling\[MF,", text) is not None,
                        "Expected a single inverse Dirac mass in the tree term")
    mass = native["mass"]
    term, = mass["terms_inputform"]
    checkt3a4_dirac_weyl_require(spin_chain(term) == "Bar[NewFermion],NewFermion"
            and mass["prefactors"] == [-1], "Native Dirac mass changed")


def field(name):
    return tuple(G.var(f"{name}{i}") for i in range(2))


def contract(a, matrix, b):
    return sum(Fraction(matrix[i, j]) * a[i] * b[j]
               for i in range(len(a)) for j in range(len(b)))


def derivative(expression, variable):
    terms = {}
    for key, coefficient in expression.terms.items():
        if variable in key:
            index = key.index(variable)
            terms[key[:index] + key[index+1:]] = (-1)**index * coefficient
    return G(terms)


def substitute(expression, replacement):
    result = G.scalar(0)
    for key, coefficient in expression.terms.items():
        term = G.scalar(coefficient)
        for variable in key:
            term *= replacement.get(variable, G.var(variable))
        result += term
    return result


def solve_heavy(action):
    heavy = ("chi0", "chi1", "eta0", "eta1")
    equations = [derivative(action, variable) for variable in heavy]
    matrix = sp.Matrix([[row.terms.get((variable,), 0) for variable in heavy]
                       for row in equations])
    sources = [substitute(row, dict.fromkeys(heavy, G.scalar(0))) for row in equations]
    coefficients = -matrix.inv()
    solution = dict(zip(heavy, (sum(
        Fraction(coefficients[i, j]) * row for j, row in enumerate(sources)
    ) for i in range(len(heavy)))))
    checkt3a4_dirac_weyl_require(all(substitute(row, solution) == 0 for row in equations),
            "Heavy field solution is not stationary")
    for name in ("chi", "eta"):
        bad = {key: -value if key.startswith(name) else value
               for key, value in solution.items()}
        checkt3a4_dirac_weyl_require(any(substitute(row, bad) != 0 for row in equations),
                f"Regression control failed to detect a flipped {name} field")
    return substitute(action, solution)


def checkt3a4_dirac_weyl_audit(native):
    read_prefactors(native)
    eps = sp.Matrix([[0, 1], [-1, 0]])
    pauli = [sp.Matrix([[0, 1], [1, 0]]), -sp.I*eps, sp.diag(1, -1)]
    zero, eye = sp.zeros(2), sp.eye(2)
    gamma0 = sp.BlockMatrix([[zero, eye], [eye, zero]]).as_explicit()
    gammas = [gamma0, *(sp.BlockMatrix([[zero, s], [-s, zero]]).as_explicit()
                        for s in pauli)]
    gamma5 = sp.I*gammas[0]*gammas[1]*gammas[2]*gammas[3]
    pl, pr = (sp.eye(4)-gamma5)/2, (sp.eye(4)+gamma5)/2
    c0 = sp.I*gammas[2]*gamma0
    checkt3a4_dirac_weyl_require(c0.T == -c0 and c0**2 == -sp.eye(4)
            and all(c0.inv()*g*c0 == -g.T for g in gammas),
            "Declared C fails its matrix identities")

    p, q, chi, eta = map(field, ("p", "q", "chi", "eta"))
    ps, qs, chis, etas = map(field, ("ps", "qs", "chis", "etas"))
    z = (G.scalar(0), G.scalar(0))
    p4, q4 = p + z, q + z
    pbar, qbar = z + ps, z + qs
    # F_D = (chi, -eps eta*) and its Dirac adjoint in the same gamma basis.
    f4 = chi + (-etas[1], etas[0])
    fbar = (-eta[1], eta[0]) + chis
    mass = Fraction(17)
    dirac = -mass * contract(fbar, sp.eye(4), f4)
    checkt3a4_dirac_weyl_require(dirac == -mass*wedge(eta, chi) + mass*wedge(etas, chis),
            "Dirac mass reduction changed")
    y2 = contract(fbar, pl, q4)
    checkt3a4_dirac_weyl_require(y2 == wedge(eta, q) and contract(qbar, pr, f4) == -wedge(etas, qs),
            "Yukawa-2 chiral reduction changed")
    # The barred variables are independent Grassmann generators and conjugate
    # products are compared with reversed order.
    contacts = {}
    for rho in (1, -1):
        c = rho*c0
        y1 = contract(p4, c*pl, f4)
        checkt3a4_dirac_weyl_require(y1 == rho*wedge(p, chi)
                and contract(pbar, c*pr, fbar) == -rho*wedge(ps, chis),
                "Yukawa-1 chiral reduction changed")
        llss = contract(q4, c*pl, p4)
        checkt3a4_dirac_weyl_require(llss == rho*wedge(q, p)
                and contract(pbar, c*pr, qbar) == -rho*wedge(ps, qs),
                "Native LLSS chiral reduction changed")
        action = -mass*wedge(eta, chi) + 2*y1 + 3*y2
        contacts[rho] = solve_heavy(action)
        checkt3a4_dirac_weyl_require(contacts[rho] == Fraction(6, mass)*llss and llss != 0,
                "Stationary UV action does not match the native tree LLSS")
    flipped_y1 = contract(p4, -c0*pl, f4)
    flipped_llss = contract(q4, -c0*pl, p4)
    compensated_action = -mass*wedge(eta, chi) - 2*flipped_y1 + 3*y2
    checkt3a4_dirac_weyl_require(contacts[-1] == -contacts[1]
            and solve_heavy(compensated_action) == contacts[1]
            and -Fraction(6, mass)*flipped_llss == contacts[1],
            "C sign and Yukawa rephasing check failed")
    return {
        "format": "t3-a4-declared-dirac-weyl-tree-v1",
        "model": "A_-4",
        "passed": True,
        "weyl_embedding": "F_D=(chi,-epsilon eta*) with epsilon_12=+1",
        "declared_GammaCC": "rho i gamma^2 gamma^0, rho=+1 chosen",
        "Lorentz_factors_PL": {"y1": "+rho", "y2": "+1", "Dirac_mass": "-1", "LLSS": "+rho"},
        "tree_spinor_factor_relative_to_native": "+1 for rho=+1",
        "native_mass_has_flavour_index":
            re.search(r"Coupling\[MF,\s*\{Index\[", native["mass"]["terms_inputform"][0])
            is not None,
        "stationary_heavy_equations_exact": 4,
        "chiral_spin_chain_products_verified": 7,
        "wrong_stationary_sign_rejected": True,
        "rho_flip_at_fixed_native_parameters_flips_LLSS": True,
        "rho_flip_with_y1_redefinition_preserves_UV_and_LLSS": True,
        "native_GammaCC_numerical_matrix_measured": False,
        "full_one_loop_C5_certified": False,
    }


def checkt3a4_dirac_weyl_main():
    parser = argparse.ArgumentParser(description='Check live A(-4) Matchete tree spin chains in an explicit Weyl convention.\n\nThe charge-conjugation matrix is a declared representation of the native\nabstract algebra. The tree comparison covers the Lorentz structure with the\nweak tensors and Yukawa spurions kept as external factors.\n')
    parser.add_argument("native_tree", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source = args.native_tree.read_bytes()
    report = checkt3a4_dirac_weyl_audit(json.loads(source.decode("utf-8-sig")))
    report["native_tree_sha256"] = sha256(source).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("A(-4) Dirac-to-Weyl reduction and stationary F-only LLSS contact: PASSED")
    print("Report:", args.output)

# RunPhysicalB1WeylAudit reference
#!/usr/bin/env python3













run_physicalb1_weyl_audit_ROOT=Path(__file__).resolve().parents[2]



BASE=Path('output/general_observable/physical_normalisation/b1_02')
COMPONENT=Path('Reports/output/full/multiplicity/component_support_audit.json')
GENERATOR=Path('Reports/output/full/multiplicity/matchete_generator_analysis.json')
COVARIANCE=Path('Reports/output/full/multiplicity/cg_covariance_audit.json')
FROZEN=Path('output/general_observable/lo_direct_one_loop/provisional_inputs')
BENCHMARK=Path('configs/benchmarks')
# GitHub main at commit 0b210f18... fetched read-only on 2026-11-03.
# Git blob IDs protect against silently assuming different local source rules.
SOURCE_GIT_BLOBS={
 'Lagrangian/interactions/T3Topology.wl':'a45a099a8b766cbad0114a0559cb0bcb80895649',
 'Lagrangian/model/T3Fields.wl':'65467ede6ef06a7743e3ca2878debf777dc94507',
 'Lagrangian/model/LagrangianBuilder.wl':'98d549cda503b751380dc10c4a56212e5312ccd8',
 'Lagrangian/model/SU2Invariants.wl':'dbe0cd490204dec363fcf4278f079b58c8ddcefc',
 'validation/direct_one_loop/BuildT3DirectOneLoopInputs.py':'976a5c6303c637b7d1e45942a8dfa06f7e780ac7',
 'validation/direct_one_loop/core.py':'abbf261fbf2ca2561482d3e53b84452d1654610e',
 'RGE/running/rgbeta/T3RGBetaModel.wl':'7af7a4ddf99a7e38210543a21b3b1cda203eaf02',
}
HEAD='0b210f18f6a2cfb10fff03059e2ec4a73d2195a4'


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def _git_blob_sha1(data: bytes) -> str:
    """Compute the Git blob object ID for the *supplied bytes*."""
    header = b'blob ' + str(len(data)).encode('ascii') + b'\0'
    return hashlib.sha1(header + data).hexdigest()


def gitblob(p, *, normalize_eol: bool = False):
    """Compute a source blob ID; optionally permit CRLF -> LF only.

    Git checks out LF-tracked files as CRLF under common Windows settings.
    Normalization here is deliberately restricted to line endings: no text
    parsing, whitespace removal, Git filters, or content modifications.
    """
    data = p.read_bytes()
    if normalize_eol:
        # A bare CR is not normal Windows CRLF conversion; fail closed.
        run_physicalb1_weyl_audit_require(b'\r' not in data.replace(b'\r\n', b''),
                'UNSUPPORTED SOURCE DRIFT: lone CR byte in '+str(p))
        data = data.replace(b'\r\n', b'\n')
    return _git_blob_sha1(data)


def read(p):
    run_physicalb1_weyl_audit_require(p.is_file(),'Missing local input: '+str(p))
    return json.loads(p.read_text(encoding='utf-8-sig'))
def run_physicalb1_weyl_audit_git_revision(root):
    try:
        process=subprocess.run(['git','-C',str(root),'rev-parse','HEAD'],capture_output=True,text=True,timeout=6)
        return process.stdout.strip() if process.returncode==0 else None
    except (OSError,subprocess.TimeoutExpired):return None


def run_physicalb1_weyl_audit_guard_source(root):
    checks={}
    for rel,expected in SOURCE_GIT_BLOBS.items():
        p=root/rel
        run_physicalb1_weyl_audit_require(p.is_file(),'Missing local source '+rel)
        raw_blob=gitblob(p)
        canonical_blob=gitblob(p, normalize_eol=True)
        match=canonical_blob==expected
        checks[rel]={
            'git_blob_sha1':canonical_blob,
            'working_tree_raw_git_blob_sha1':raw_blob,
            'sha256':digest(p),
            'github_main_blob_match':match,
            'crlf_normalization_applied':raw_blob!=canonical_blob,
            'source_bytes_match_after_line_ending_normalization':match,
        }
        run_physicalb1_weyl_audit_require(match,'UNSUPPORTED SOURCE DRIFT in '+rel+
                '; changes beyond CRLF/LF conversion rejected. Upload actual local file for updated audit')
    return checks


def rotations(source):
    run_physicalb1_weyl_audit_require(not source.get('errors'),'Invalid generator audit')
    us={1:np.eye(1,dtype=complex)}
    for rec in source['representations']:
        run_physicalb1_weyl_audit_require(rec.get('status')=='generator_algebra_verified','Generator audit not passed')
        d=int(rec['dimension'])
        vals=rec['U_columns_are_weight_eigenvectors']
        u=np.array([[complex(sp.N(sp.sympify(s,locals={'I':sp.I}),18)) for s in row] for row in vals],complex)
        run_physicalb1_weyl_audit_require(u.shape==(d,d) and np.linalg.norm(u.conj().T@u-np.eye(d))<2e-10,'Bad generator rotation')
        us[d]=u
    run_physicalb1_weyl_audit_require(set(us)=={1,2,3},'Missing SU2 rotations')
    return us


def name_for_benchmark(short, dims):
    d1,d2,df,a=dims
    return f'T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{"m" if a<0 else "p"}{abs(a)}'


def current_native(native_dir):
    if native_dir is None:
        return {'provided':False,'observed':False,'reason':'No fresh native Matchete output supplied'}
    out={}
    for tag in ('A_p0','B_m1','C_m1'):
        path=native_dir/(tag+'.json')
        rec=read(path)
        run_physicalb1_weyl_audit_require(rec.get('format')=='t3-b1-native-restricted-action-v1' and
                rec.get('model')==tag and
                rec.get('status')=='NativeActionTermsIsolated_PhysicalDictionaryPending',
                'Unexpected native output schema/status: '+str(path))
        run_physicalb1_weyl_audit_require(rec.get('physical_source_certified') is False and
                rec.get('source_gammaCC_concrete_matrix_measured') is False,
                'False native physical-certificate promotion: '+str(path))
        checks=rec.get('tests',{})
        run_physicalb1_weyl_audit_require(checks and all(val is True for val in checks.values()),'Native checks not passed')
        for y in ('y1','y2'):
            run_physicalb1_weyl_audit_require(rec['yukawas'][y]['original_term_count']>=1 and
                    rec['yukawas'][y]['hc_term_count']>=1,'Missing genuine Yukawa/HC decomposition')
        out[tag]={'native_terms_observed':True,'sha256':digest(path),
                  'mass_terms':rec.get('mass_term_count'),
                  'yukawa_original_hc_counts':{y:(rec['yukawas'][y]['original_term_count'],
                                                  rec['yukawas'][y]['hc_term_count']) for y in ('y1','y2')}}
    return {'provided':True,'observed':True,'representatives':out,
            'absolute_GammaCC_phase_measured':False}


def compare_one(short,dims,cases,bench,us,inp):
    b1=construct_components(cases[dims],bench,us,short)
    gotM=complex_array(inp['fermion_mass_gev'])
    gotY=np.zeros_like(b1['Y']);gotZ=np.zeros_like(b1['Z'])
    run_physicalb1_weyl_audit_require(len(inp['vertices'])==2,'Restricted model should have two vertices')
    entries={x['name']:x for x in inp['vertices']}
    run_physicalb1_weyl_audit_require(set(entries)=={'y1_HC','y2_HC'},'Vertex labels/orientations changed')
    gotY=complex_array(entries['y2_HC']['field']);gotZ=complex_array(entries['y1_HC']['conjugate'])
    run_physicalb1_weyl_audit_require(gotY.shape==b1['Y'].shape and gotZ.shape==b1['Z'].shape and gotM.shape==b1['M'].shape,'Unexpected frozen shape')
    mass_res=relative(gotM,b1['M'])
    # Production candidate uses + conj(y1,y2); the mathematically derived
    # L_Y has - conj(y1,y2) in this explicitly chosen four-spinor convention.
    # Simultaneous minus on Y,Z is a common external-neutrino rephasing.
    rephaseY=relative(gotY,-b1['Y']);rephaseZ=relative(gotZ,-b1['Z'])
    fixedY=relative(gotY,b1['Y']);fixedZ=relative(gotZ,b1['Z'])
    run_physicalb1_weyl_audit_require(max(mass_res,rephaseY,rephaseZ)<2.e-9,short+': frozen Weyl inputs differ beyond common external field rephase')
    return {'model':short,'fermion_type':b1['fermion_type'],
            'n_heavy_weyl':b1['M'].shape[0],
            'shape_M':list(b1['M'].shape),'shape_YZ':list(b1['Y'].shape),
            'residuals':{'mass':mass_res,'Y_after_global_minus':rephaseY,
                         'Z_after_global_minus':rephaseZ,'Y_fixed_basis':fixedY,
                         'Z_fixed_basis':fixedZ},
            'global_external_neutrino_rephase_is_harmless':True,
            'triplet_metric':encode(b1['metric']) if dims[2]==3 else None,
            'physically_verified':False,
            'pending_B2_basis':True}


def run_physicalb1_weyl_audit_audit(root,native_dir):
    report={'format':'t3-b1-matchete-to-weyl-v1',
      'github_reference_commit':HEAD,'local_git_revision':run_physicalb1_weyl_audit_git_revision(root),
      'execution_utc':datetime.now(timezone.utc).isoformat(),
      'physical_source_certified':False,'physical_B1_scope_complete':False,
      'native_action_observed':False,'relative_physical_factors_verified':False,
      'needs_B2_SU2_dictionary':True,'models':[],'checks':{}}
    report['checks']['source_blobs']=run_physicalb1_weyl_audit_guard_source(root)
    report['checks']['spinor_identity']=four_spinor_witness()
    report['checks']['spurion_dirac']=spurion_charge(False)
    report['checks']['spurion_majorana']=spurion_charge(True)
    report['weyl_rules_mathematically_verified']=True
    native=current_native(native_dir)
    report['native']=native
    report['native_action_observed']=native['observed']
    component=read(root/COMPONENT);gen=read(root/GENERATOR);cov=read(root/COVARIANCE)
    run_physicalb1_weyl_audit_require(not component.get('errors') and len(component.get('cases',[]))==16,'Bad all-16 CG source audit')
    run_physicalb1_weyl_audit_require(cov.get('status')=='cg_generator_covariance_verified','CG Ward audit not accepted')
    us=rotations(gen)
    cases={tuple(int(rec['model'][k]) for k in ('dS1','dS2','dF','alpha')):rec for rec in component['cases']}
    valid={tuple(int(rec['model'][k]) for k in ('dS1','dS2','dF','alpha')):rec.get('all_covariant') for rec in cov['models']}
    run_physicalb1_weyl_audit_require(len(cases)==16 and len(valid)==16 and all(valid.values()),'Native CG covariance unsupported')
    for short,dims in model_specs():
        benchpath=root/BENCHMARK/(name_for_benchmark(short,dims)+'.json')
        frozenpath=root/FROZEN/(short+'.json')
        bench=read(benchpath);inp=read(frozenpath)
        run_physicalb1_weyl_audit_require(inp.get('model')==short,'Frozen model name mismatch')
        run_physicalb1_weyl_audit_require(inp.get('provenance',{}).get('benchmark_sha256')==digest(benchpath),
                'Frozen benchmark provenance mismatch: '+short)
        run_physicalb1_weyl_audit_require(abs(float(inp['renormalization_scale_gev'])-float(bench['base_state']['mu_gev']))<1e-8,
                'Scale mismatch: '+short)
        item=compare_one(short,dims,cases,bench,us,inp)
        item['benchmark_sha256']=digest(benchpath);item['frozen_input_sha256']=digest(frozenpath)
        report['models'].append(item)
    report['status']='All16ConditionalCandidateWeylTensorsReconstructed_PhysicalDictionaryPending'
    report['count_conditional_comparison_passed']=len(report['models'])
    return report


def run_physicalb1_weyl_audit_main():
    p=argparse.ArgumentParser(description='Read-only B1 all-16 physical-normalisation audit, explicitly fail closed.\n\nRun in repository root. Reads existing native CG audits, benchmarks and\nprovisional Weyl inputs; does not invoke the old component builder. Does NOT\npromote an agreement with the old provisional builder to source certification.\n')
    p.add_argument('--project-root',type=Path,default=run_physicalb1_weyl_audit_ROOT)
    p.add_argument('--native-dir',type=Path,default=None)
    p.add_argument('--output-dir',type=Path,default=run_physicalb1_weyl_audit_ROOT/BASE)
    p.add_argument('--self-test',action='store_true')
    args=p.parse_args()
    if args.self_test:
        four_spinor_witness();spurion_charge(False);spurion_charge(True)
        print('B1 chosen-basis Grassmann and spurion identities: PASS; native proof: NOT RUN')
        return 0
    try:
        result=run_physicalb1_weyl_audit_audit(args.project_root,args.native_dir)
        exitcode=0
    except Exception as exc:
        result={'status':'Blocked','error':str(exc),'error_type':type(exc).__name__,
                'github_reference_commit':HEAD,'local_git_revision':run_physicalb1_weyl_audit_git_revision(args.project_root),
                'model_results_not_certified':True,'physical_source_certified':False,
                'native_action_observed':False,'weyl_rules_mathematically_verified':False,
                'relative_physical_factors_verified':False,'needs_B2_SU2_dictionary':True,
                'physical_B1_scope_complete':False}
        exitcode=2
    args.output_dir.mkdir(parents=True,exist_ok=True)
    output=args.output_dir/'all16_component_check.json'
    try:
        with output.open('x',encoding='utf-8') as fd:
            json.dump(result,fd,indent=2,sort_keys=True)
            fd.write('\n')
    except FileExistsError:
        print('REFUSING TO OVERWRITE: '+str(output),file=sys.stderr)
        return 3
    print(result['status'],'models:',len(result.get('models',[])),'physical_source_certified: FALSE')
    if exitcode:print(result.get('error',''),file=sys.stderr)
    return exitcode

# RunPhysicalB1NativeCoefficientAudit reference
#!/usr/bin/env python3










run_physicalb1_native_coefficient_audit_ROOT = Path(__file__).resolve().parents[2]



run_physicalb1_native_coefficient_audit_guard_source = run_physicalb1_weyl_audit_guard_source
run_physicalb1_native_coefficient_audit_git_revision = run_physicalb1_weyl_audit_git_revision  # noqa E402


MODELS = ('A_p0', 'B_m1', 'C_m1')
AUDIT_STATUS = 'All16ConditionalCandidateWeylTensorsReconstructed_PhysicalDictionaryPending'
STATUS = 'ThreeNativeActionsCoefficientAndChiralityVerified_AbsoluteCCAndB2Pending'
CC_STATUS = 'NativeAbstractCCAlgebraVerified_NumericOrientationPending'


def load(path: Path) -> dict:
    run_physicalb1_native_coefficient_audit_require(path.is_file(), 'Missing evidence: '+str(path))
    value = json.loads(path.read_text(encoding='utf-8-sig'))
    run_physicalb1_native_coefficient_audit_require(isinstance(value, dict), 'Expected JSON object: '+str(path))
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_all16(value: dict) -> dict:
    run_physicalb1_native_coefficient_audit_require(value.get('status') == AUDIT_STATUS and
            value.get('count_conditional_comparison_passed') == 16 and
            value.get('physical_source_certified') is False,
            'Missing successful 16/16 CONDITIONAL comparison; source certification must remain false')
    run_physicalb1_native_coefficient_audit_require(value.get('native_action_observed') is True,
            'Prior all-16 run did not observe three native actions')
    models = value.get('models')
    run_physicalb1_native_coefficient_audit_require(isinstance(models, list) and len(models) == 16, 'Expected 16 model records')
    expected = {m for m, _ in model_specs()}
    run_physicalb1_native_coefficient_audit_require({m.get('model') for m in models} == expected,
            'All-16 set has missing or duplicate models')
    results = {}
    for item in models:
        run_physicalb1_native_coefficient_audit_require(item.get('physically_verified') is False, 'False source certificate in all16 model')
        data = item.get('residuals')
        run_physicalb1_native_coefficient_audit_require(isinstance(data, dict), 'Missing model relative tensor residuals')
        required = ('mass', 'Y_after_global_minus', 'Z_after_global_minus')
        import math
        for key in required:
            val = data.get(key)
            run_physicalb1_native_coefficient_audit_require(type(val) in (int, float) and math.isfinite(val) and 0 <= val < 2e-9,
                    f"{item['model']}: invalid residual {key}={val!r}")
        results[item['model']] = {k: data[k] for k in required}
    return {'conditional_models': 16,
            'max_mass_relative_residual': max(x['mass'] for x in results.values()),
            'max_Y_relative_residual': max(x['Y_after_global_minus'] for x in results.values()),
            'max_Z_relative_residual': max(x['Z_after_global_minus'] for x in results.values()),
            'models': results}


def check_cc(value: dict) -> dict:
    run_physicalb1_native_coefficient_audit_require(value.get('format') == 't3-b1-native-cc-abstract-v2' and
            value.get('status') == CC_STATUS and value.get('model') == 'A_p0',
            'Unexpected native CC witness schema/status')
    tests = value.get('checks')
    run_physicalb1_native_coefficient_audit_require(isinstance(tests, dict) and len(tests) == 6 and all(x is True for x in tests.values()),
            'One or more installed abstract CC identities failed')
    for key in ('chosen_numeric_gamma_matrix_test_performed_here',
                'installed_numeric_gamma_cc_sign_measured',
                'cross_package_spinor_phase_certified', 'physical_source_certified'):
        run_physicalb1_native_coefficient_audit_require(value.get(key) is False, 'Native abstract witness cannot claim '+key)
    manifest = value.get('installed_symbol_manifest', {})
    run_physicalb1_native_coefficient_audit_require(isinstance(manifest, dict) and str(manifest.get('symbol_full_name', '')).endswith('GammaCC'),
            'Installed GammaCC metadata missing')
    return {'abstract_native_cc_checks': 6,
            'installed_numeric_gamma_cc_sign_measured': False,
            'installed_symbol_manifest': manifest}


def build(root: Path, native: Path, prior: Path, cc: Path | None) -> dict:
    inventory = run_physicalb1_native_coefficient_audit_guard_source(root)
    actions = {}
    for model in MODELS:
        src = native/(model+'.json')
        actions[model] = {'sha256': sha(src), **verify_record(load(src), model)}
    prior_record = load(prior)
    conditional = check_all16(prior_record)
    # Bind the three structurally parsed native files to the EXACT files that
    # the prior successful 16-model reconstruction audited.
    previous_native = prior_record.get('native', {}).get('representatives', {})
    run_physicalb1_native_coefficient_audit_require(isinstance(previous_native, dict) and set(previous_native) == set(MODELS),
            'Prior 16/16 audit has no matching three-native provenance')
    for model in MODELS:
        run_physicalb1_native_coefficient_audit_require(previous_native[model].get('sha256') == actions[model]['sha256'],
                model+': native JSON changed since the prior 16/16 audit')
    installed_cc = check_cc(load(cc)) if cc else {'status': 'NOT_EXECUTED',
        'installed_numeric_gamma_cc_sign_measured': False}
    four = four_spinor_witness()
    run_physicalb1_native_coefficient_audit_require(four.get('exact_chosen_basis_checked') is True and
            four.get('absolute_native_GammaCC_phase_measured') is False,
            'Chosen-basis mathematical witness wrongly promoted')
    # This field is intentionally a physical, observable-invariant statement,
    # independent of any unmeasured overall heavy-fermion spinor phase.
    return {
        'format': 't3-b1-native-source-factor-audit-v2',
        'status': STATUS,
        'execution_utc': datetime.now(timezone.utc).isoformat(),
        'local_git_revision': run_physicalb1_native_coefficient_audit_git_revision(root),
        'guarded_source_blobs': inventory,
        'native_action_witnesses': actions,
        'native_actions_structurally_verified_count': 3,
        'mass_coefficient_contract': {'Dirac_A_p0': '-1', 'Majorana_B_m1': '-1/2',
                                      'Majorana_C_m1': '-1/2'},
        'yukawa_original_and_hc_coefficient_contract': 'positive 1 (each), in all three actions',
        'previous_conditional_16': conditional,
        'previous_conditional_audit_sha256': sha(prior),
        'native_cc_abstract_probe': installed_cc,
        'chosen_basis_algebra': four,
        'spurion': {'Dirac': spurion_charge(False),'Majorana': spurion_charge(True)},
        'checks': {'native_mass_yukawa_and_hc_structure': True,
                   'restricted_flags_checked': True,
                   'conditional_all16_residuals_small': True,
                   'exact_chosen_basis_weyl_algebra': True},
        'limitations': [
            'Native symbolic GammaCC not anchored to a concrete 4x4 gamma matrix sign',
            'No physical Matchete-RGBeta SU2 CG component axes or relative phases',
            'Three representatives do not independently measure the remaining 13 native actions',
            'Frozen all16 inputs are conditional candidate, not external Feynman rule certification',
            'No physical one-loop amplitude/source normalisation certificate was issued'],
        'relative_physical_factors_verified': False,
        'physical_source_certified': False,
        'physical_source_certified_models': 0,
        'physical_B1_scope_complete': False,
        'safe_to_integrate_into_production': False,
        'EFT_or_running_performed': False}


def handoff(report: dict) -> str:
    a = report['previous_conditional_16']
    return ('# B1 next-batch: native source coefficient and chirality witness\n\n'
      f'- Local Git revision: `{report["local_git_revision"]}`. Source byte equivalence checked against pinned Git blobs.\n'
      '- Native symbolic actions A_+0, B_-1, C_-1: **3/3 structurally checked** (original and HC for both Yukawas, spinor/projector orientation, mass and symmetry prefactors).\n'
      '- Extracted mass coefficient: Dirac `-1`, Majorana `-1/2` **once**; Yukawa originals and HC `+1` for each.\n'
      f'- Prior conditional 16/16 maximum relative residuals: mass `{a["max_mass_relative_residual"]:.4g}`, '
      f'Y `{a["max_Y_relative_residual"]:.4g}`, Z `{a["max_Z_relative_residual"]:.4g}`.\n'
      '- A native GammaCC probe, if supplied, verifies symbolic Matchete identities only; an overall numerical sign relative to the declared Weyl representation remains **unmeasured**.\n'
      '- Relative CG phases/normalisations from B2 remain **unmeasured** in this B1 audit. No source-certified neutrino mass coefficient.\n'
      '- Common neutrino sign reversal of both Y and Z is a field rephasing; not a physical factor-of-two discrepancy.\n'
      '- Physical certifications: **0/16**, even after all checks pass.\n'
      '- Safe to integrate into production: **NO**. Native mass/Yukawa structural coefficients and chosen-basis identities may be used as source-grounded inputs to the later joint physical-dictionary step.\n'
      '- No production files, frozen inputs, GitHub, EFT, or RGE changed.\n')


def run_physicalb1_native_coefficient_audit_main() -> int:
    ap = argparse.ArgumentParser(description='B1 independent structural action coefficient/chiral audit (no production edits).\n\nReads three NATIVE Matchete action exports and the PREVIOUS completed B1 all-16\nconditional audit. Does not regenerate frozen tensors. Writes a new evidence\nfolder; refuses overwriting. Optional abstract GammaCC witness can be supplied.\n')
    ap.add_argument('--project-root', type=Path, default=run_physicalb1_native_coefficient_audit_ROOT)
    ap.add_argument('--native-dir', type=Path, required=True)
    ap.add_argument('--conditional-audit', type=Path, required=True)
    ap.add_argument('--cc-abstract-json', type=Path)
    ap.add_argument('--output-dir', type=Path, required=True)
    args = ap.parse_args()
    root = args.project_root.resolve()
    def resolve(p): return p if p.is_absolute() else root / p
    out = resolve(args.output_dir)
    if out.exists():
        print('BLOCKED: output folder already exists: '+str(out), file=sys.stderr)
        return 3
    try:
        r = build(root, resolve(args.native_dir), resolve(args.conditional_audit),
                  resolve(args.cc_abstract_json) if args.cc_abstract_json else None)
    except (ActionContractError, ValueError, KeyError, TypeError, OSError) as exc:
        print('BLOCKED (no output written): '+str(exc), file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=False)
    (out/'native_action_coefficients.json').write_text(json.dumps(r,indent=2,sort_keys=True)+'\n',
                                                      encoding='utf-8')
    (out/'HANDOFF.md').write_text(handoff(r),encoding='utf-8')
    print(STATUS+'; native=3/3; prior_conditional=16/16; physical_source_certified=FALSE')
    print('Evidence: '+str(out/'native_action_coefficients.json'))
    return 0


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('CheckT3A4DiracWeyl', 'RunPhysicalB1WeylAudit', 'RunPhysicalB1NativeCoefficientAudit')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.physical_weyl_audits <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'CheckT3A4DiracWeyl':
        checkt3a4_dirac_weyl_main()
    elif check == 'RunPhysicalB1WeylAudit':
        raise SystemExit(run_physicalb1_weyl_audit_main())
    elif check == 'RunPhysicalB1NativeCoefficientAudit':
        raise SystemExit(run_physicalb1_native_coefficient_audit_main())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
