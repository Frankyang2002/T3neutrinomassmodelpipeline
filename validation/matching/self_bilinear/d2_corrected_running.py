"""Independent validation calculations: d2 corrected running.

Original source-specific checks and their acceptance gates remain distinct.
"""
from __future__ import annotations

import sys as _validation_cli_sys
if not __package__:
    from pathlib import Path as _ValidationPath
    _validation_cli_sys.path.insert(0, str(_ValidationPath(__file__).resolve().parents[3]))
    _validation_cli_sys.dont_write_bytecode = True

import argparse
import json
import sys
from pathlib import Path
import numpy as np
from validation.rge.wilson.adm import gauge_ward_residual
from validation.rge.wilson.basis import build_basis
from validation.rge.wilson.coordinates import embed_formal_llss
from validation.rge.wilson.coordinates import embed_c5
from validation.matching.rough_inputs import builder
from validation.rge.wilson.interchange import Background
from validation.rge.wilson.workflow import run_wilson
from Numerical.matching.ScalarMatching import project_master
from RGE.general.GenerateGeneralT3RGBetaBasis import quartic_declaration_source
import ast
from hashlib import sha256
from itertools import permutations
import sympy as sp
from validation.matching.background.general_batch1_api import load_batch1
from validation.matching.conditional.two_model_native_laurent_batch11 import ALL_SYMBOLS
from validation.matching.conditional.two_model_native_laurent_batch11 import SOFT_PATHS
from validation.matching.conditional.two_model_native_laurent_batch11 import parse_laurent
from Numerical.matching.ScalarMatching import b0bar
from Numerical.matching.mass_basis.FermionMassBasis import _heavy_mass_basis_data
from validation.rge.GeneralT3DynamicFermionWilson import uv_from_json
from validation.rge.native_quartic_action import quartic_prefactor_audit_compact as compact
from validation.rge.native_quartic_action import quartic_prefactor_audit_parse_permutations as parse_permutations
from validation.rge.native_quartic_action import scalar_component_prefactor
from validation.matching.RunT3D2NativeLLSSAudit import B1_SUBDIR
from validation.matching.RunT3D2NativeLLSSAudit import B2_SUBDIR
from validation.matching.RunT3D2NativeLLSSAudit import HBAR
from validation.matching.RunT3D2NativeLLSSAudit import MODEL
from validation.matching.RunT3D2NativeLLSSAudit import QUARTICS
from validation.matching.RunT3D2NativeLLSSAudit import ROOT as runt3d2llss_portal_handoff_ROOT
from validation.matching.RunT3D2NativeLLSSAudit import SECTORS
from validation.matching.RunT3D2NativeLLSSAudit import TOL
from validation.matching.RunT3D2NativeLLSSAudit import archived_cross_portal
from validation.matching.RunT3D2NativeLLSSAudit import arithmetic
from validation.matching.RunT3D2NativeLLSSAudit import encode_native
from validation.matching.RunT3D2NativeLLSSAudit import insist
from validation.matching.RunT3D2NativeLLSSAudit import native_split_scalar_squared_masses
from validation.matching.RunT3D2NativeLLSSAudit import portal_subset_audit
from validation.matching.RunT3D2NativeLLSSAudit import project
from validation.matching.RunT3D2NativeLLSSAudit import read_json
from validation.matching.RunT3D2NativeLLSSAudit import read_terms
from validation.matching.RunT3D2NativeLLSSAudit import sha
from validation.matching.RunT3D2NativeLLSSAudit import split_matchete_sum

# RunDMinus2CorrectedEFT1 reference
#!/usr/bin/env python3








rund_minus2_correctedeft1_ROOT=Path(__file__).resolve().parents[3]











DEFAULT=Path('output/parallel_t3/rough_inputs/fit16_cc2dcbec4a/a/D_m2')

def triplet_rotation():
    s=1/np.sqrt(2)
    U=np.array([[s,0,-1j*s],[0,-1,0],[-s,0,-1j*s]],complex)
    O=np.zeros((6,6),float)
    for a in range(3):
        for b in range(3):
            z=U[a,b]
            O[2*a:2*a+2,2*b:2*b+2]=((z.real,-z.imag),(z.imag,z.real))
    assert np.linalg.norm(O.T@O-np.eye(6))<1e-12
    R=np.eye(8);R[:6,:6]=O.T
    return R


def corrected_portal(ns):
    G=builder._cg()
    J=np.array([[0,0,1],[0,-1,0],[1,0,0]],float)
    invariant=np.einsum('aij,ak->ijk',G,J,optimize=True)
    portal=np.zeros((ns,)*4,complex)
    for i,j,k in np.argwhere(np.abs(invariant)>1e-14):
        portal+=invariant[i,j,k]*builder._monomial(
            builder._u(ns,0,int(i)),builder._u(ns,0,int(j)),
            builder._u(ns,4,int(k)),builder._u(ns,10,0,True))
    return portal


def read_inputs(folder):
    files={
        'boundary.npz':('C_LLSS_formal_muF','C5_hard'),
        'background.npz':('mu_gev','Y','lambda4','g2','gY','g3'),
        'saved_native_trajectory.npz':('mu_eft1_gev','eft1__lambdaT3')}
    ret={}
    for fname,keys in files.items():
        path=folder/fname
        with np.load(path,allow_pickle=False) as data:
            for k in keys:
                if k not in data:raise KeyError(f'{path}: missing {k}; has {data.files}')
                ret[k]=data[k].copy()
    return ret


def ward(full,basis):
    return {
        group:[gauge_ward_residual(full,tf,ts) for tf,ts in basis.generators()[group]]
        for group in ('SU2','U1')
    }


def llhh(full,basis):
    leptons=[f for weak in basis.leptons for f in weak]
    block=full[np.ix_(leptons,leptons,range(4),range(4))]
    return block.reshape(3,2,3,2,4,4).transpose(0,2,1,3,4,5)



def prepare(folder):
    d=read_inputs(folder)
    basis=build_basis('D_-2')
    mu=np.asarray(d['mu_gev'],float)
    native_mu=np.asarray(d['mu_eft1_gev'],float)
    if mu.ndim!=1 or native_mu.shape!=mu.shape:
        raise ValueError('Incorrect saved background/native scale shapes')
    if np.max(np.abs(mu-native_mu))/max(np.max(abs(mu)),1.)>1e-10:
        raise ValueError('Saved RGBeta and canonical background scales disagree')
    if len(mu)<2 or np.any(mu<=0) or np.unique(mu).size!=mu.size:
        raise ValueError('Missing/nonunique/invalid EFT1 scales')
    ix=np.argsort(mu)
    mu=mu[ix]
    y=np.asarray(d['Y'],complex)[ix]
    q_old=np.asarray(d['lambda4'],float)[ix]
    g=np.column_stack([np.asarray(d[k],float)[ix] for k in ('g2','gY','g3')])
    z=np.asarray(d['eft1__lambdaT3'])[ix]
    old_portal=builder.quartic_unit_tensors('D_-2')['lambdaT3']
    new_portal=corrected_portal(basis.ns)
    delta=new_portal-old_portal
    q_new=q_old+2*np.real(z[:,None,None,None,None]*delta[None,:,:,:,:])
    if not np.isfinite(q_new).all():raise ValueError('Nonfinite corrected quartic trajectory')
    if not all(np.allclose(q_new,q_new.swapaxes(1,k),atol=1e-11,rtol=1e-11)
               for k in (2,3,4)):
        raise ValueError('Corrected quartic permutation symmetry failure')
    raw=np.asarray(d['C_LLSS_formal_muF'],complex)
    if raw.shape!=(3,3,2,2,8,8):
        raise ValueError(f'Unexpected formal boundary shape {raw.shape}')
    c5hard=np.asarray(d['C5_hard'],complex)
    if c5hard.shape!=(3,3):raise ValueError('Incorrect C5 hard seed')
    c0=embed_formal_llss(raw,basis,triplet_rotation(),1.)
    c0+=embed_c5(c5hard,basis)
    background=Background(
        basis, np.log(mu),y,q_new,g,basis.generators(),
        {'input_path':str(folder),
         'source':'retained background; D(-2) J portal corrected at each saved scale'})
    return basis,background,c0,mu,q_old,q_new


def diagnostics(name,result,basis):
    c0=np.asarray(result['C_initial'])
    c1=np.asarray(result['C_final'])
    c5=np.asarray(result['C5_final'])
    ll=llhh(c1,basis)
    independent,residual=project_master(ll,enforce_pure=False)
    if np.linalg.norm(independent-c5)>max(1e-24,1e-8*np.linalg.norm(c5)):
        raise RuntimeError('Two independent C5 projectors disagree')
    print(f'\n{name}:')
    print('  ||C5(MF)|| [GeV^-1]:',f'{np.linalg.norm(result["C5_initial"]):.12e}')
    print('  ||C5(MS)|| [GeV^-1]:',f'{np.linalg.norm(c5):.12e}')
    print('  ||LLHH(MS)|| [GeV^-1]:',f'{np.linalg.norm(ll):.12e}')
    print('  LLHH Weinberg projection residual:',f'{residual:.12e}')
    print('  ||full C(MF)||:',f'{np.linalg.norm(c0):.12e}')
    print('  ||full C(MS)||:',f'{np.linalg.norm(c1):.12e}')
    print('  Wilson at MS SU2 max-entry:',
          ' '.join(f'{r:.6e}' for r in ward(c1,basis)['SU2']))
    print('  Wilson at MS U1 max-entry:',
          ' '.join(f'{r:.6e}' for r in ward(c1,basis)['U1']))
    print('  RHS evaluations:',result['metadata']['rhs_evaluations'])
    print('  LL first-order C5 norm:',
          f'{np.linalg.norm(result["leading_log_C5_linearized"]):.12e}')
    print('  C5(MS) [GeV^-1]:')
    print(np.array2string(c5,precision=7))
    return c5


def rund_minus2_correctedeft1_main():
    a=argparse.ArgumentParser(description='Run corrected D(-2) full 45-Weyl EFT1 Wilson RGE, without refitting Yukawas.\n\nEFT order: UV -> all F integrated out at MF (retained formal boundary)\n-> EFT1 with BOTH scalars active to MS -> scalar threshold (NOT done here).\n\nReuses the installed repository Wilson ADM and saved native EFT1 background.\nAt every background scale, corrects ONLY the D(-2) lambdaT3 portal component\nusing the spherical spin-one metric J. The retained formal Wilson boundary\ngets the triplet scalar map O only; NO lepton epsilon.\n\nNumerical-candidate results, not physical certification:\nGammaCC/Weyl signed factor, complete one-loop ADM, singlet-phase/source mapping\nand scalar matching remain uncertain. Saved inputs and production code unchanged.\n')
    a.add_argument('--input',type=Path,default=DEFAULT)
    a.add_argument('--solver',choices=['RK2','DOP853'],default='RK2')
    a.add_argument('--steps',type=int,default=4)
    a.add_argument('--rtol',type=float,default=1e-6)
    a.add_argument('--atol',type=float,default=1e-21)
    a.add_argument('--variant',choices=['fonseca_eq22_six_term','ward_covariant_candidate'],
                   default='fonseca_eq22_six_term')
    a.add_argument('--compare-frozen',action='store_true',
                   help='Run second case with background frozen at MF for comparison')
    args=a.parse_args()
    if args.steps<1:a.error('--steps must be >=1')
    basis,bg,initial,mu,qold,qnew=prepare(args.input)
    mf=float(mu[-1]);ms=float(mu[0])
    print('=== D(-2) corrected EFT1: full Wilson evolution ===',flush=True)
    print('Input:',args.input,flush=True)
    print(f'MF={mf:.12g} GeV, MS={ms:.12g} GeV',flush=True)
    print(f'Solver={args.solver}, steps={args.steps}, ADM={args.variant}',flush=True)
    print('Canonical map: triplet O only; J-corrected quartic at ALL saved scales.',flush=True)
    print('Quartic MF change norm:',f'{np.linalg.norm(qnew[-1]-qold[-1]):.12e}',flush=True)
    print('Quartic MS change norm:',f'{np.linalg.norm(qnew[0]-qold[0]):.12e}',flush=True)
    w0=ward(initial,basis)
    print('Initial Ward SU2:', ' '.join(f'{x:.5e}' for x in w0['SU2']),flush=True)
    print('Initial Ward U1:', ' '.join(f'{x:.5e}' for x in w0['U1']),flush=True)
    if max(w0['SU2']+w0['U1'])>1e-9:
        raise RuntimeError('Initial corrected tensor fails canonical Ward')
    print('Running full coupled EFT1 tensor ...',flush=True)
    result=run_wilson(basis,initial,bg,mf,ms,
                      adm_variant=args.variant,solver=args.solver,steps=args.steps,
                      rtol=args.rtol,atol=args.atol)
    fullc5=diagnostics('SAVED RUNNING BACKGROUND',result,basis)
    if args.compare_frozen:
        y0=np.repeat(bg.y[-1:,:,:,:],len(mu),axis=0)
        q0=np.repeat(bg.quartic[-1:,:,:,:,:],len(mu),axis=0)
        g0=np.repeat(bg.gauge_couplings[-1:,:],len(mu),axis=0)
        fb=Background(basis,bg.t.copy(),y0,q0,g0,bg.generators,
                      {'mode':'MF background frozen'})
        print('Running frozen-MF comparison ...',flush=True)
        frozen=run_wilson(basis,initial,fb,mf,ms,
                          adm_variant=args.variant,solver=args.solver,steps=args.steps,
                          rtol=args.rtol,atol=args.atol)
        fc5=diagnostics('FROZEN MF BACKGROUND',frozen,basis)
        print('\nFull/frozen ||C5|| ratio:',
              f'{np.linalg.norm(fullc5)/max(np.linalg.norm(fc5),1e-300):.12g}')
        print('Relative matrix difference:',
              f'{np.linalg.norm(fullc5-fc5)/max(np.linalg.norm(fc5),1e-300):.12g}')
    print('\nNo production or saved files modified.')
    print('Candidate ADM only; GammaCC/Weyl sign, scalar threshold and SMEFT NOT certified.')

# RunT3D2LLSSPortalHandoff reference
MAT = QUARTICS[1]
RGB = "lambdaT3GeneralQ001102I1"
CG = "T3ExtraCGQ001102I1"
DECLARATIONS = Path("output/general_t3_stage22/rgbeta_native_declarations.json")
TENSORS = Path("output/parallel_t3/wilson/matchete_native_tensors.json")
MASS_SYMBOL = "muT3GeneralS2Sq"


def record(rows, symbol):
    selected = [row for row in rows if row["symbol"] == symbol]
    insist(len(selected) == 1, f"Expected a unique source record for {symbol}")
    return selected[0]


def split_lagrangian(path, minus, plus, mat_coupling):
    first = "Index[d$$1, T3BSMd3]"
    second = "Index[d$$2, T3BSMd3]"
    coupling = f"Coupling[{MAT}, {{}}, 0]"
    terms = [term for term in split_matchete_sum(path.read_text(encoding="utf-8-sig"))
             if coupling in term]
    insist(len(terms) == 6, "Expected six terms in the split extra-portal action")
    result = sp.S.Zero
    for term in terms:
        factors = (
            f"Bar[Field[NewScalar1, Scalar, {{{first}}}, {{}}]]",
            f"CG[{CG}, {{{first}, {second}}}]",
            f"Field[NewScalar1, Scalar, {{{second}}}, {{}}]",
        )
        for factor in factors:
            insist(term.count(factor) == 1, "Extra-portal triplet pair changed")
            term = term.replace(factor, "1")
        term = term.replace(f"Bar[{coupling}]", "cbar").replace(coupling, "c")
        term = term.replace("Field[T3Scalar2Minus, Scalar, {}, {}]", "u")
        term = term.replace("Field[T3Scalar2Plus, Scalar, {}, {}]", "v")
        expr = ast.parse(term.replace("^", "**"), mode="eval").body
        result += arithmetic(expr, {
            "u": minus, "v": plus, "c": mat_coupling,
            "cbar": sp.conjugate(mat_coupling), "I": sp.I,
        }, {})
    return sp.expand(result)


def quartic_conversion(root, provenance):
    paths = {
        "rgbeta_native_declarations": root / DECLARATIONS,
        "matchete_quartic_tensors": root / TENSORS,
        "rgbeta_extra_registration": quartic_declaration_source(root,"D_-2",allow_legacy_archive=True)[0],
        "rgbeta_representations": root / "RGE/running/rgbeta/T3RGBetaModel.wl",
        "rgbeta_quadratic_registration": root / "RGE/running/rgbeta/RunBetaFunctions.wl",
    }
    provenance.update({name: sha(path) for name, path in paths.items()})
    mat = record(read_json(paths["matchete_quartic_tensors"])["models"][MODEL]["tensors"], MAT)
    rgb = record(read_json(paths["rgbeta_native_declarations"])["models"][MODEL]["declarations"], RGB)
    insist(mat["species"] == ["S1", "S1dag", "S2dag", "S2dag"] and
           mat["dimensions"] == [3, 3, 1, 1] and
           mat["components"] == ["1", "0", "0", "0", "1", "0", "0", "0", "1"] and
           mat["potential_prefactor"] == "1", "Unexpected native Matchete portal tensor")
    fields = ("S1", "Bar[S1]", "Bar[S2]", "Bar[S2]")
    insist(compact(rgb["fields_inputform"]) == "{" + ",".join(fields) + "}" and
           compact(rgb["invariant_inputform"]) == "del[SU2L[S2],#1,#2]&" and
           compact(rgb["coupling_factor_inputform"]) == f"6*Matrix[{RGB}][##1]&" and
           rgb["self_conjugate"] is False, "RGBeta native portal declaration changed")
    arr = parse_permutations(rgb["unique_arrangements_inputform"])
    # Each saved permutation sends the field slots to argument positions.
    words = {tuple(fields[perm.index(i)] for i in range(1, 5)) for perm in arr}
    insist(len(arr) == len(words) == 12 and words == set(permutations(fields)),
           "RGBeta native portal permutation orbit changed")
    _, declaration, registration_hashes = quartic_declaration_source(root,"D_-2",allow_legacy_archive=True)
    registration = compact(declaration)
    provenance.update(registration_hashes)
    reps = compact(paths["rgbeta_representations"].read_text(encoding="utf-8-sig"))
    quadratic = compact(paths["rgbeta_quadratic_registration"].read_text(encoding="utf-8-sig"))
    insist(f"AddQuartic[{RGB},{{S1,Bar@S1,Bar@S2,Bar@S2}},"
           "GroupInvariant->(del[SU2L@S2,#1,#2]&),SelfConjugate->False]" in registration and
           "T3RGBetaRep[3]:=SU2L[S2]" in reps and
           "V2=mu2*(Bar[S])^2+h.c." in quadratic and
           f"AddScalarMass[{MASS_SYMBOL},{{Bar@S2,Bar@S2}}" in quadratic,
           "RGBeta source field conventions changed")

    u, v, c_re, c_im = sp.symbols("u v c_re c_im", real=True)
    c = c_re + sp.I * c_im
    path = root / B2_SUBDIR / MODEL / "native_matching/data/eft1_after_F_tree_inputform.txt"
    left = split_lagrangian(path, u, v, c)
    # S1†S1 factors out because both triplet tensors are the identity.
    # RGBeta's 6/24 includes the four canonical complex-field leg factors.
    # Factoring S1†S1 removes two of these legs, leaving 1/2.
    factor = scalar_component_prefactor(6, len(arr)) * 2
    potential = sp.expand(factor * (c * (u - sp.I * v)**2 + sp.conjugate(c) * (u + sp.I * v)**2))
    insist(left == potential and left != 0 and left != -potential,
           "Canonical real-field portal shapes or normalization differ")
    seed = read_json(path.with_name("eft1_after_F_wilson_seed.json"))["SelfBilinearMassBasis"]
    insist(seed["minus_field"] == "T3Scalar2Minus" and seed["plus_field"] == "T3Scalar2Plus" and
           seed["mass_relation"] == "Mminus^2=MS^2-2 Re(kappa); Mplus^2=MS^2+2 Re(kappa)",
           "Native self-bilinear mass convention changed")
    mass, kappa = sp.symbols("mass_squared kappa", real=True)
    rgbeta_v2 = mass * (u**2 + v**2) / 2 + kappa * potential.subs({c_re: 1, c_im: 0})
    insist(sp.hessian(rgbeta_v2, (u, v)) == sp.diag(mass + 2 * kappa, mass - 2 * kappa),
           "RGBeta potential failed the split-mass check")
    return {
        "operator": "(S1† S1) (S2†)^2 + h.c.",
        "matchete_coupling": MAT, "rgbeta_coupling": RGB, "matchete_from_rgbeta_factor": -1,
        "matchete_lagrangian_polynomial_per_S1_norm_sq": str(left),
        "rgbeta_potential_polynomial_per_S1_norm_sq": str(potential),
        "exact_signed_real_action_identity": True,
        "exact_RGBeta_split_mass_hessian": True,
        "field_convention": "Same complex S2 field in both actions, S2=(Minus+i Plus)/sqrt(2).",
        "triplet_intertwiner": "Any unitary basis change preserves S1† S1.",
    }


def snapshot(root, provenance):
    folder = root / B1_SUBDIR / MODEL
    trajectory = load_batch1(folder)
    provenance["batch1_manifest"] = sha(folder / "manifest.json")
    provenance["batch1_trajectory"] = sha(folder / "trajectories.npz")
    insist(trajectory.manifest["model"] == MODEL, "Saved trajectory model changed")
    endpoints = {}
    for threshold in ("fermion", "scalar"):
        path = folder / f"{threshold}_matching_input.json"
        raw = path.read_bytes()
        # Batch1 was archived on Windows. Accept the identical text in LF/CRLF.
        crlf = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        hashes = {sha256(x).hexdigest() for x in (raw, crlf)}
        insist(trajectory.manifest[f"{threshold}_matching_input_sha256"] in hashes,
               f"Saved {threshold} endpoint checksum mismatch")
        provenance[path.stem] = sha256(raw).hexdigest()
        endpoints[threshold] = read_json(path)
    f, s = endpoints["fermion"], endpoints["scalar"]
    insist(f["all_heavy_fermions_to_integrate_out_together"] is True and
           f["both_heavy_scalar_multiplets_remain_light"] is True and
           s["both_heavy_scalar_multiplets_to_integrate_out_together"] is True and
           0 < s["scale_GeV"] < f["scale_GeV"], "Saved threshold sequence changed")
    return f, s, trajectory.at_fermion_threshold(), trajectory.at_scalar_threshold()


def check_scalar_source(root, provenance):
    """Verify the normal and anomalous split-leg kernels symbolically."""
    path = root / SOFT_PATHS[MODEL]
    provenance["native_scalar_threshold"] = sha(path)
    regular, pole = parse_laurent(path.read_text(encoding="utf-8-sig"), MODEL)
    w, x, lam, extra, m1, minus, plus, scale, h = (
        ALL_SYMBOLS[n] for n in ("W12bar", "WExtrabar", "lam", "extrabar", "m1",
                                 "mminus", "mplus", "MUBAR2", "hbar")
    )

    def kernel(m):
        return 1 + (m1**2 * sp.log(scale / m1**2) - m**2 * sp.log(scale / m**2)) / (m1**2 - m**2)

    factor = -h / sp.sqrt(3)
    minus_vertex = (lam + extra) * (w + x)
    plus_vertex = (lam - extra) * (w - x)
    finite = factor * (minus_vertex * kernel(minus) + plus_vertex * kernel(plus))
    # Both expressions contain the same three native mass logarithms.
    identity = sp.cancel(regular - finite) == 0
    pole_identity = sp.cancel(pole - factor * (minus_vertex + plus_vertex)) == 0
    insist(identity and pole_identity, "Native split-scalar LLHH kernel changed")
    return {"exact_finite_identity": identity, "exact_pole_identity": pole_identity}


def source_scalar_projection(split_pr, scalar_m2, mu_s):
    """Finite ordered native LLHH response for each unit scalar Higgs portal."""
    w_minus, w_plus = split_pr
    w = (w_minus + 1j * w_plus).conj() / np.sqrt(2)
    x = (w_minus - 1j * w_plus).conj() / np.sqrt(2)
    b_minus, b_plus = (b0bar(scalar_m2[0], m, mu_s) for m in scalar_m2[1:])
    mean, diff = (b_minus + b_plus) / 2, (b_minus - b_plus) / 2
    coefficient = -2 * HBAR / np.sqrt(3)
    return {
        "per_unit_native_lambdaT3": coefficient * (w * mean + x * diff),
        "per_unit_conjugated_native_lambdaT3ExtraQ020101I1": coefficient * (w * diff + x * mean),
    }


def audit(root):
    terms, provenance, _ = read_terms(root)
    conversion = quartic_conversion(root, provenance)
    scalar_check = check_scalar_source(root, provenance)
    f, s, uv_values, eft_values = snapshot(root, provenance)
    mu_f, mu_s = float(f["scale_GeV"]), float(s["scale_GeV"])
    uv = uv_from_json(MODEL, f["native_uv_rgbeta_couplings_at_muF"], mu_f=mu_f)
    basis = _heavy_mass_basis_data(uv, offdiagonal_atol=0.0, imaginary_atol=0.0,
                                  takagi_residual_rtol=TOL, takagi_residual_atol=TOL)
    extra_y = uv.general_couplings["y2Conj"]
    if basis.right_rotation is not None:
        extra_y = extra_y @ basis.right_rotation
    ordinary, ordinary_map_error = archived_cross_portal(
        root, f["native_uv_rgbeta_couplings_at_muF"], provenance
    )
    extra = -complex(uv_values[RGB])
    values = {"MF": basis.masses_gev, "y1": basis.y1, "y2": basis.y2,
              "y2Conj": extra_y, QUARTICS[0]: ordinary, MAT: extra}
    f_m2 = native_split_scalar_squared_masses(uv_values)
    s_m2 = native_split_scalar_squared_masses(eft_values)
    checks = portal_subset_audit(terms, values, mu_f, f_m2)
    projected = project([term for term in terms if term.family in (*QUARTICS, "tree")], values, mu_f)
    tree = np.stack([projected[sec, "PR", "tree", "tree"] for sec in SECTORS])
    outputs = {}
    for family in QUARTICS:
        finite = np.stack([
            projected[sec, "PR", family, "constant"] + projected[sec, "PR", family, "log"]
            for sec in SECTORS
        ])
        outputs[family] = {
            "hard_plus_soft_checks": checks[family],
            "regular_PR_by_real_scalar_GeVinv": dict(zip(SECTORS, finite)),
            "finite_hard_over_tree_LLSS_frobenius": float(np.linalg.norm(finite) / np.linalg.norm(tree)),
            "ordered_native_LLHH_scalar_threshold_GeVinv": source_scalar_projection(finite, s_m2, mu_s),
        }
    return {
        "model": MODEL, "status": "D2IsolatedLLSSPortalBoundaryAndScalarThresholdChecked",
        "scale_GeV": {"fermion": mu_f, "scalar": mu_s},
        "extra_portal_conversion": conversion, "native_matchete_portals_muF": {QUARTICS[0]: ordinary, MAT: extra},
        "ordinary_portal_map_residual": ordinary_map_error,
        "mass_bilinear_conversion": "kappa_Matchete=-muT3GeneralS2Sq_RGBeta; no scalar rephasing",
        "scalar_masses_squared_GeV2": {k: dict(zip(("S1", *SECTORS), x))
                                       for k, x in (("at_F", f_m2), ("at_S", s_m2))},
        "scalar_source_kernel_checks": scalar_check,
        "isolated_portals": outputs, "source_sha256": provenance,
        "eft1_wilson_running_included": False,
        "full_renormalised_LLSS_boundary_computed": False,
        "physical_C5_SMEFT_computed": False,
        "order": "One-loop F hard LLSS times one-loop scalar bubble is a partial two-loop LLHH term.",
    }


def runt3d2llss_portal_handoff_main():
    parser = argparse.ArgumentParser(description='Match the isolated D(-2) LLSS scalar portals and project onto the scalar threshold.')
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = audit(runt3d2llss_portal_handoff_ROOT)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, default=encode_native, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8")
    print("D(-2) signed extra portal action and split-scalar projection: PASSED")
    for name, row in report["isolated_portals"].items():
        residual = row["hard_plus_soft_checks"]["hard_plus_soft_vs_direct_UV_leading_power"]
        ratio = row["finite_hard_over_tree_LLSS_frobenius"]
        print(f"{name}: hard + soft vs direct UV {residual:.3e}, finite LLSS/tree {ratio:.6%}")
    print("Finite scalar-threshold response computed per unit native Higgs portal.")
    print("Full LLSS boundary, EFT1 Wilson running and physical SMEFT C5: pending")
    print(f"Report: {args.output}")


def main():
    """Dispatch an individual independent check; no change to its arguments."""
    import sys
    checks = ('RunDMinus2CorrectedEFT1', 'RunT3D2LLSSPortalHandoff')
    if len(sys.argv) < 2 or sys.argv[1] not in checks:
        print("Usage: python -m validation.matching.self_bilinear.d2_corrected_running <check> [options]")
        print("Checks:", ", ".join(checks))
        return 0 if len(sys.argv) > 1 and sys.argv[1] in ("-h", "--help") else 2
    check = sys.argv.pop(1)
    if check == 'RunDMinus2CorrectedEFT1':
        rund_minus2_correctedeft1_main()
    elif check == 'RunT3D2LLSSPortalHandoff':
        runt3d2llss_portal_handoff_main()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
