"""Six-model A/D/E self-bilinear tensor, RGE and one-scale C5 batch audit.

A(-2), A(0), D(-2), D(0), E(-2), E(0).
Production source and fitted benchmark files are read only. Uses the exact
published one-scale Matchete kernel already saved in this repository; it is
NOT a new mass-eigenstate Matchete Match[] and NOT sequential EFT matching.

Run from repository root:
 python -u -X utf8 -m validation.matching.scalar.VerifySixT3SelfBilinearBatch --all --run-id six_self_v1
"""
from __future__ import annotations
import sys as _v59_sys


import argparse
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
from typing import Any

import mpmath as mp
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[3]
MODELS = ("A_-2", "A_+0", "D_-2", "D_+0", "E_-2", "E_+0")
REP = {"A": (1, 3, 2), "D": (3, 1, 2), "E": (3, 3, 2)}
MASS_NAMES = {-2: "muT3GeneralS2Sq", 0: "muT3GeneralS1Sq"}
EXTRA_NAMES = {-2: ("lambdaT3ExtraQ020101I1", "lambdaT3GeneralQ020101I1"),
                0: ("lambdaT3ExtraQ021010I1", "lambdaT3GeneralQ021010I1")}
SYMBOLIC = ROOT / "output/studies/general_scalar_extended/complete_scalar_symbolic"
OUTPUT = ROOT / "output/studies/general_scalar_extended/six_self_bilinear_batch"
NATIVE = ROOT / "validation/lagrangian/NativeUVValidation.wl"
STAGE22 = ROOT / "output/general_t3_stage22/matchete_tensors.json"
REGISTRY = ROOT / "RGE/running/rgbeta/QuarticRegistry.json"
FORMAT = "t3-six-self-bilinear-rge-tensor-c5-candidate-v1"


def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError("T3 six-self audit: " + reason)


def load_json(path: Path) -> dict:
    require(path.is_file(), "missing file: " + str(path))
    obj = json.loads(path.read_text(encoding="utf-8-sig"))
    require(isinstance(obj, dict), "JSON object required: " + str(path))
    return obj


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def cjson(z: complex) -> dict:
    z = complex(z)
    require(np.isfinite([z.real, z.imag]).all(), "nonfinite complex number")
    return {"real": float(z.real), "imag": float(z.imag)}


def mjson(a: np.ndarray) -> dict:
    a = np.asarray(a, dtype=complex)
    require(a.shape == (3, 3) and np.isfinite(a).all(), "bad C5 matrix")
    return {"real": a.real.tolist(), "imag": a.imag.tolist(),
            "frobenius_norm": float(np.linalg.norm(a))}


def decode_matrix(payload: dict, shape: tuple[int, int]) -> np.ndarray:
    require(isinstance(payload, dict) and set(payload) == {"real", "imag"},
            "complex matrix schema")
    a = np.asarray(payload["real"], dtype=float) + 1j * np.asarray(payload["imag"], dtype=float)
    require(a.shape == shape and np.isfinite(a).all(), "complex matrix dimensions")
    return a


def tag(model: str) -> str:
    return model.replace("-", "m").replace("+", "p")


def verify_summary(folder: Path) -> dict:
    o = load_json(folder / "summary.json")
    rows = o.get("models")
    require(isinstance(rows, list) and len(rows) == 16, "expected 16-model symbolic summary")
    statuses = {r.get("model"): r.get("status") for r in rows}
    require(len(statuses) == 16 and all(not r.get("errors") for r in rows),
            "symbolic batch incomplete or contains errors")
    require(all(statuses[m] == "SymbolicRGExportedMatchingUnverified" for m in MODELS),
            "self-model symbolic RG exports failed")
    require(all(statuses[m] == "SymbolicRGExportedMassBasisBlocked"
                for m in ("B_-1", "C_-1")), "unexpected mixed-model mass status")
    require(o.get("physical_matchete_rgbeta_mapping_certified") is False and
            o.get("full_sequential_wilson_matching_performed") is False,
            "symbolic summary certification flags changed")
    return {"models": 16, "statuses": statuses, "sha256": sha(folder / "summary.json")}


def verify_rg_exports(folder: Path, model: str) -> dict:
    alpha = int(model.split("_")[1])
    sym = MASS_NAMES[alpha]
    row = folder / tag(model)
    status, lag = load_json(row / "status.json"), load_json(row / "lagrangian.json")
    require(status.get("status") == "SymbolicRGExportedMatchingUnverified" and not status.get("errors") and
            lag.get("status") == "Success" and lag.get("quadratic_included") == 1 and
            lag.get("quadratic_expected") == 1 and lag.get("matching_performed") is False,
            model + ": incomplete UV Lagrangian")
    result = {"mass_symbol": sym}
    for stage in ("uv", "eft1"):
        p = row / (stage + "_rgbeta.json")
        o = load_json(p)
        meta = o.get("metadata", {})
        betas = o.get("report_betas", {})
        require(o.get("format") == "general-t3-quadratic-rgbeta-experimental-v1" and
                o.get("status") == "SuccessCandidateMassBeta" and
                o.get("physical_mapping_certified") is False and
                o.get("mass_eigenstate_threshold_matching_performed") is False and
                meta.get("GeneralScalarModel") == model and
                meta.get("GeneralScalarStage") == stage.upper() and
                meta.get("QuadraticKind") == ("self_s1" if alpha == 0 else "self_s2") and
                meta.get("QuadraticMassSymbol") == sym and
                meta.get("GeneralScalarQuarticBetaBasis") == "RGBetaFullQuarticProjection" and
                isinstance(betas, dict) and {"mS1Sq", "mS2Sq", sym} <= set(betas) and
                set(o.get("beta_symbols", [])) == set(betas),
                model + ": malformed " + stage + " RGE export")
        require(all(isinstance(x, str) and x.strip() and
                    not any(bad in x for bad in ("BetaTerm[", "Missing[", "$Failed", "$Aborted", "Indeterminate"))
                    for x in betas.values()), model + ": unresolved " + stage + " beta")
        require(sym in betas[sym], model + ": mass beta lacks its own mass parameter")
        result[stage] = {"beta_count": len(betas), "mass_beta": betas[sym],
                         "source_sha256": sha(p)}
    return result


def verify_convention_sources(model: str) -> dict:
    alpha = int(model.split("_")[1])
    mat = ROOT / "Lagrangian/interactions/ScalarPotential.wl"
    rgb = ROOT / "RGE/running/rgbeta/RunBetaFunctions.wl"
    mt, rt = mat.read_text(encoding="utf-8"), rgb.read_text(encoding="utf-8")
    require('"Expression" -> PlusHc[contribution]' in mt and
            'contribution = coupling[] product' in mt and
            'V2=mu2*(Bar[S])^2+h.c.' in rt,
            "Matchete Lagrangian/RGBeta scalar potential source convention changed")
    symbol = MASS_NAMES[alpha]
    field = "S1" if alpha == 0 else "S2"
    pattern = r"AddScalarMass\[" + symbol + r",\{Bar @ " + field + r",Bar @ " + field + r"\}"
    require(re.search(pattern, rt) is not None, "RGBeta holomorphic mass registration changed")
    source = ROOT / "validation/conventions/couplings/portal_normalisation.py"
    require("RGBETA_MBL_EQUATION" in source.read_text(encoding="utf-8"),
            "missing RGBeta Lagrangian sign source")
    registry = load_json(REGISTRY)["models"][model]
    mat_name, rgb_name = EXTRA_NAMES[alpha]
    x = [q for q in registry["new_rgbeta_symbols"] if q["name"] == rgb_name]
    expected = (["Bar @ H", "Bar @ H", "Bar @ S1", "Bar @ S2"] if alpha == -2
                else ["Bar @ H", "Bar @ H", "S1", "S2"])
    require(len(x) == 1 and x[0]["fields"] == expected and
            x[0]["matchete_basis_name"] == mat_name[:-1] + "#" and
            x[0]["mapping_status"] == "NotNormalised", model + ": unexpected quartic registry")
    return {"matchete_mass_operator": "+muMat Q+h.c. in Lagrangian",
            "rgbeta_mass_operator": "+muRGB Q+h.c. in scalar potential",
            "conditional_mass_map": "muRGB = -kNative*muMat after component-basis alignment",
            "conditional_extra_quartic_map": "lambdaMat = -lambdaRGB after component-basis alignment",
            "matchete_extra": mat_name, "rgbeta_extra": rgb_name,
            "matchete_source_sha256": sha(mat), "rgbeta_source_sha256": sha(rgb),
            "registry_sha256": sha(REGISTRY),
            "triplet_component_basis_mapping_certified": False}


def parse_native_number(raw: str) -> complex:
    """Restricted numeric Matchete InputForm; no symbolic evaluation or code."""
    require(isinstance(raw,str) and re.fullmatch(r"[0-9ISqrt\s+\-*/^()\[\]]+",raw) is not None,
            "unsafe or nonnumeric native CG entry")
    text=raw.replace("Sqrt[","sqrt(").replace("]",")").replace("^","**")
    expr=sp.sympify(text,locals={"I":sp.I,"sqrt":sp.sqrt})
    require(not expr.free_symbols and expr.is_finite is True,"native CG entry not finite number")
    v=complex(sp.N(expr,24))
    require(np.isfinite([v.real,v.imag]).all(),"native CG entry overflow")
    return v


def validate_native_result(obj: dict, model: str) -> complex:
    alpha = int(model.split("_")[1])
    d = REP[model[0]][0 if alpha == 0 else 1]
    species = ("S1dag" if alpha == 0 else "S2dag")
    require(obj.get("format") == "t3-six-self-native-bilinear-tensor-v1" and
            obj.get("status") == "NativeMassTensorExtracted" and
            obj.get("model") == model and obj.get("dimension") == d and
            obj.get("species") == [species, species] and
            obj.get("native_metric_proportional_identity") is True and
            obj.get("mass_operator_in_full_lagrangian") is True and
            len(obj.get("operator_names", [])) == 1 and
            obj.get("rgbeta_matchete_vertex_map_certified") is False,
            model + ": invalid native tensor certificate")
    raw = obj.get("native_metric_inputform")
    require(isinstance(raw, list) and len(raw) == d and
            all(isinstance(a, list) and len(a) == d for a in raw),
            "native CG dimension mismatch")
    tensor = np.asarray([[parse_native_number(x) for x in a] for a in raw], dtype=complex)
    factor = complex(parse_native_number(obj["native_metric_factor_inputform"]))
    require(abs(factor) > 1e-14 and np.allclose(tensor, factor*np.eye(d),rtol=2e-12,atol=2e-13),
            "native CG not proportional to unit matrix")
    return factor


def triangle_integral(mf: float, ms1_sq: float, ms2_sq: float, *, dps: int = 52) -> mp.mpf:
    """Independent Euclidean loop: ∫_0∞ t dt/[(t+MF²)(t+m1²)(t+m2²)]."""
    require(min(mf,ms1_sq,ms2_sq) > 0 and np.isfinite([mf,ms1_sq,ms2_sq]).all(),
            "triangle mass arguments invalid")
    with mp.workdps(dps):
        mass = mp.mpf(str(mf))
        a = mp.mpf(str(ms1_sq))/mass**2
        b = mp.mpf(str(ms2_sq))/mass**2
        return +(mp.quad(lambda t: t/((t+1)*(t+a)*(t+b)),
                         [0,mp.mpf("0.00001"),mp.mpf("0.001"),mp.mpf("0.1"),1,10,mp.inf])/mass**2)


def kernel_weights(source: Path, mf: np.ndarray, ms1sq: float, ms2sq: float,
                   split_species: str, split_sq: tuple[float,float],
                   *, dps: int = 52) -> tuple[np.ndarray,np.ndarray,dict]:
    """Exact one-generation source C5 divided by Yukawas, with lambdaT3=1.

    Compare each absolute mass-dependent value against an independent integral.
    The SU2 factor is determined by the *source* and checked to be identical
    at six separate mass points, not advertised as independently certified.
    """
    from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5
    from Lagrangian.matching.coefficients.WeinbergCoefficient import extract_one_generation_loop_kernel
    raw=source.read_text(encoding="utf-8-sig")
    require(all(t in raw for t in ("Coupling[MF,", "Coupling[MS1,", "Coupling[MS2,",
                                     "Coupling[lambdaT3,", "Coupling[y1,", "Coupling[y2,")),
            "mass-sensitive one-scale Matchete source not complete")
    expr=extract_one_generation_loop_kernel(parse_matchete_c5(raw))
    symbols = tuple(sp.Symbol(x) for x in ("MF","MS1","MS2","lambdaT3","hbar"))
    require(expr.free_symbols <= set(symbols) and
            set(symbols[:3]) | {symbols[3]} <= expr.free_symbols,
            "Matchete one-scale loop kernel has unexpected symbols")
    require(sp.simplify(expr.subs(symbols[3], 0)) == 0,
            "source C5 not zero at lambdaT3=0")
    require(sp.simplify(expr - symbols[3]*expr.subs(symbols[3],1)) == 0,
            "source C5 not lambdaT3-linear")
    fn=sp.lambdify(symbols,expr,modules="mpmath")
    source_weights=[[],[]]
    factors=[]; comparisons=[]
    with mp.workdps(dps):
        hbar=1/(16*mp.pi**2)
        for idx,m0 in enumerate(mf):
            m=mp.mpf(str(float(m0)))
            for branch,mass_sq in enumerate(split_sq):
                a=split_sq[branch] if split_species == "S1" else ms1sq
                b=split_sq[branch] if split_species == "S2" else ms2sq
                exact=mp.mpc(fn(m,mp.sqrt(mp.mpf(str(a))),mp.sqrt(mp.mpf(str(b))),1,hbar))
                integral=triangle_integral(float(m0),a,b,dps=dps)
                reference=hbar*m*integral
                require(abs(reference)>mp.mpf("1e-80") and abs(exact)>mp.mpf("1e-80"),
                        "one-scale loop is unexpectedly zero")
                fac=exact/reference
                require(abs(fac.imag)<mp.mpf("1e-10")*max(abs(fac),mp.mpf("1e-50")),
                        "unexpected complex source SU2 coefficient")
                factors.append(fac)
                comparisons.append({"heavy_generation":idx+1,"mass_gev":float(m0),
                                    "branch":"plus" if branch==0 else "minus",
                                    "source_kernel_gev_inverse":float(exact.real),
                                    "integral_hbar_MF_gev_inverse":float(reference),
                                    "source_over_integral":cjson(complex(fac))})
                source_weights[branch].append(float(exact.real))
        k=factors[0]
        scatter=max(float(abs(x-k)/max(abs(x),abs(k))) for x in factors)
        require(scatter < 2e-9, "Matchete kernel fails independent triangle mass-dependence consistency")
        if str(source).replace('\\','/').endswith('T3_A_alpha_m2/data/c5_coefficient.txt'):
            require(abs(k+2/mp.sqrt(3))<mp.mpf('2e-9'),
                    "A(-2) absolute source group coefficient changed")
    result={"kernel_mass_dependence_verified":True,
            "source_su2_coefficient_from_matchete":cjson(complex(k)),
            "coefficient_constancy_max_relative_error":scatter,
            "independent_triangle_integral_points":6,
            "comparison":comparisons,
            "absolute_su2_coefficient_independently_derived":False,
            "source_sha256":sha(source)}
    return np.asarray(source_weights[0]),np.asarray(source_weights[1]),result


def lift_flavour(weights: np.ndarray, y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    w=np.asarray(weights,dtype=complex)
    require(w.shape==(3,) and y1.shape == y2.shape == (3,3),"flavour matrix shapes")
    a,b=y1.conjugate(),y2.conjugate()
    c=(a*w)@b.T+(b*w)@a.T
    require(np.isfinite(c).all() and np.allclose(c,c.T,rtol=1e-11,atol=1e-27),
            "C5 not complex symmetric")
    return c


def candidate_channels(plus: np.ndarray, minus: np.ndarray, *, lam_t3: complex,
                       extra_rgb: complex, mu_rgb: complex, alpha: int,
                       cg_ratio: complex = 1+0j, matchete_sign: int = -1) -> dict:
    """Mass-split normal/anomalous spectral continuation; conditional map.

    alpha=-2 uses <S2 S2>, phase mu/abs(mu);
    alpha= 0 uses <S1dag S1dag>, phase conjugate(mu)/abs(mu).
    """
    require(alpha in (-2,0) and matchete_sign in (-1,1),"invalid spectral sign/alpha")
    p,m=np.asarray(plus,dtype=complex),np.asarray(minus,dtype=complex)
    require(p.shape==m.shape==(3,3) and np.isfinite(p).all() and np.isfinite(m).all(),
            "invalid normal/anomalous C5 unit kernels")
    z=complex(mu_rgb)
    phase = 0j if z==0 else (z/abs(z) if alpha==-2 else z.conjugate()/abs(z))
    normal=complex(lam_t3)*.5*(p+m)
    abnormal=matchete_sign*complex(extra_rgb).conjugate()*phase*complex(cg_ratio)*.5*(p-m)
    combined=normal+abnormal
    require(all(np.isfinite(t).all() and np.allclose(t,t.T,rtol=1e-11,atol=1e-26)
                for t in (normal,abnormal,combined)), "bad symmetric C5 channels")
    den=float(np.linalg.norm(normal))
    return {"normal":normal,"anomalous":abnormal,"total":combined,
            "relative_anomalous_norm":float(np.linalg.norm(abnormal)/den) if den>0 else None,
            "phase":phase}


def verify_geometry_and_mass_map(model: str, k: complex,
                                 masssq: float, mu: complex) -> dict:
    from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis, invariant_metric
    alpha=int(model.split('_')[1]); d=REP[model[0]][0 if alpha==0 else 1]
    field="S1" if alpha==0 else "S2"
    basis=SelfBilinearMassBasis.build(field,d,masssq,mu)
    require(not basis.tachyonic,"tachyonic reference split")
    # Compare native Matchete Cartesian k*delta and RGBeta spherical C
    # only as an SU(2) metric statement; this is not all vertex intertwiners.
    C=invariant_metric(d)
    W=basis.intertwiner
    require(np.allclose(W.T@C@W,np.eye(d),atol=2e-13),"spherical/real metric mismatch")
    mat_mu=-mu/k
    max_err=0.
    rng=np.random.default_rng(790+d+alpha)
    for _ in range(20):
        r,i=rng.normal(size=(2,d))
        s=basis.fields(r,i)
        native=W.conjugate().T@s
        vmat=masssq*np.vdot(native,native).real-2*np.real(mat_mu*k*np.dot(native.conjugate(),native.conjugate()))
        vrgb=basis.potential_old(s)
        vdiag=basis.potential_mass_basis(r,i)
        err=max(abs(vmat-vrgb),abs(vdiag-vrgb))/max(abs(vdiag),1.)
        max_err=max(max_err,float(err))
        require(err<2e-12,"Matchete/RGBeta self mass metric convention mismatch")
    return {"native_bilinear_coefficient":cjson(k),"matchete_mass_coefficient":cjson(mat_mu),
            "rgbeta_mass_coefficient":cjson(mu),
            "eigen_mass_squared_gev2":list(basis.eigen_masses_squared),
            "mass_potential_max_relative_error":max_err,
            "basis_metric_intertwiner_verified":True,
            "all_yukawa_and_quartic_vertices_mapped":False}


def reference_data(model: str) -> dict:
    family,alpha_s=model.split('_')
    alpha=int(alpha_s); d1,d2,df=REP[family]
    token=('m' if alpha<0 else 'p')+str(abs(alpha))
    path=ROOT/f'configs/benchmarks/T3_dS1_{d1}_dS2_{d2}_dF_{df}_alpha_{token}.json'
    obj=load_json(path)
    rep=obj.get('representation',{})
    require((rep.get('d_s1'),rep.get('d_s2'),rep.get('d_f'),rep.get('alpha'))==(d1,d2,df,alpha),
            "reference benchmark representation mismatch")
    o=obj['base_state']['ordinary']
    m=decode_matrix(o['MF'],(3,3))
    require(np.max(abs(m-np.diag(np.diag(m))))<1e-10 and
            np.max(abs(np.diag(m).imag))<1e-10 and np.min(m.diagonal().real)>0,
            "benchmark heavy MF not positive real diagonal")
    y1=decode_matrix(o['y1'],(3,3));y2=decode_matrix(o['y2'],(3,3))
    return {"config":obj,"ordinary":o,"file":str(path),"sha256":sha(path),
            "mf":m.diagonal().real,"y1":y1,"y2":y2}


def native_tensor_extract(model: str, out: Path, *, exe: str) -> dict:
    require(NATIVE.is_file(), "missing native tensor extraction Wolfram source")
    family,alpha=model.split('_')
    env=os.environ.copy()
    env['T3_EXPERIMENTAL_GENERAL_QUADRATICS']='1'
    env['T3_EXPERIMENTAL_GENERAL_QUARTICS']='1'
    p=out/'native_bilinear.json'
    cmd=[exe,'-file',str(NATIVE),'bilinear',str(p),family,str(int(alpha))]
    res=subprocess.run(cmd,cwd=ROOT,env=env,check=False,capture_output=True,text=True)
    (out/'native_matchete.log').write_text(res.stdout+'\n'+res.stderr,encoding='utf-8')
    require(res.returncode==0 and p.is_file(),
            model + ": live Matchete native tensor failed; see native_matchete.log: "
            +res.stdout[-600:]+res.stderr[-600:])
    return load_json(p)


def run_one(model: str, dest: Path, symbolic_run: Path, *, exe: str,
            mu_fraction: float, mu_phase: float, extra: complex,
            continuous_run: Path | None = None) -> dict:
    require(continuous_run is None, "continuous trajectory candidate runner archived")
    from validation.matching.scalar.SpectralReference import tensor_ratio
    from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis
    from validation.matching.scalar.SpectralReference import source_path
    model_dir=dest/tag(model)
    model_dir.mkdir()
    alpha=int(model.split('_')[1]);d1,d2,_=REP[model[0]]
    rge=verify_rg_exports(symbolic_run,model)
    convention=verify_convention_sources(model)
    data=reference_data(model)
    o=data['ordinary']
    species='S1' if alpha==0 else 'S2'
    chosen_m=float(o['mS1Sq' if alpha==0 else 'mS2Sq'])
    mu=chosen_m*mu_fraction*complex(math.cos(mu_phase),math.sin(mu_phase))
    native=native_tensor_extract(model,model_dir,exe=exe)
    k=validate_native_result(native,model)
    mass=verify_geometry_and_mass_map(model,k,chosen_m,mu)
    b=SelfBilinearMassBasis.build(species,d1 if alpha==0 else d2,chosen_m,mu)
    stage=load_json(STAGE22)
    cg=ROOT/f'output/group_factors/T3_{model[0]}_uv_cg_registry.json'
    checked=tensor_ratio(stage,load_json(cg),model,d1,d2)
    require(checked['matchete_extra_symbol']==EXTRA_NAMES[alpha][0] and
            checked['rgbeta_extra_symbol']==EXTRA_NAMES[alpha][1] and
            abs(complex(checked['ratio'])-1)<2e-12 and
            checked['relative_tensor_residual']<2e-12 and
            checked['native_self_metric_residual']<2e-12,
            model+": native Matchete anomalous HH tensor not aligned with T3 topology")
    source=source_path(ROOT,model)
    require(source.is_file(),"missing native one-scale C5 source: "+str(source))
    wp,wm,loop=kernel_weights(source,data['mf'],float(o['mS1Sq']),float(o['mS2Sq']),
                               species,tuple(b.eigen_masses_squared))
    plus=lift_flavour(wp,data['y1'],data['y2'])
    minus=lift_flavour(wm,data['y1'],data['y2'])
    lam=complex(float(o['lambdaT3']['real']),float(o['lambdaT3']['imag']))
    chan=candidate_channels(plus,minus,lam_t3=lam,extra_rgb=extra,mu_rgb=mu,
                            alpha=alpha,cg_ratio=complex(checked['ratio']),matchete_sign=-1)
    opposite=candidate_channels(plus,minus,lam_t3=lam,extra_rgb=extra,mu_rgb=mu,
                            alpha=alpha,cg_ratio=complex(checked['ratio']),matchete_sign=1)
    require(np.allclose(chan['normal'],opposite['normal'],rtol=0,atol=0) and
            np.allclose(chan['anomalous'],-opposite['anomalous'],rtol=1e-13,atol=1e-30),
            "sign-sensitivity scenario inconsistent")
    zero=candidate_channels(plus,minus,lam_t3=lam,extra_rgb=0,mu_rgb=mu,alpha=alpha)
    require(np.linalg.norm(zero['anomalous'])==0,"zero quartic yields nonzero anomalous contribution")
    if abs(mu)>0 and abs(extra)>0:
        require(np.linalg.norm(chan['anomalous'])>0,"nonzero mass splitting/quartic anomalous channel vanished")
    output={
        "format":FORMAT,"status":"SixSelfCandidateOneScaleTensorAndRGVerified",
        "model":model,"inputs_are_illustrative_not_fitted":True,
        "reference_benchmark_sha256":data['sha256'],
        "reference_heavy_masses_gev":data['mf'].tolist(),
        "reference_scalar_masses_squared_gev2":{"S1":float(o['mS1Sq']),"S2":float(o['mS2Sq'])},
        "reference_lambda_t3":cjson(lam),"extra_quartic_rgbeta":cjson(extra),
        "mu2_fraction":mu_fraction,"mu2_phase_rad":mu_phase,
        "mass":mass,"symbolic_rg":rge,"source_conventions":convention,
        "native_tensors":{"anomalous_to_topology_factor":cjson(complex(checked['ratio'])),
                          "relative_tensor_residual":checked['relative_tensor_residual'],
                          "native_self_metric_residual":checked['native_self_metric_residual'],
                          "stage22_sha256":sha(STAGE22),"group_cg_sha256":sha(cg),
                          "native_bilinear_sha256":sha(model_dir/'native_bilinear.json')},
        "one_scale_kernel":loop,
        "normal_c5":mjson(chan['normal']),"anomalous_c5":mjson(chan['anomalous']),
        "total_c5":mjson(chan['total']),
        "relative_anomalous_to_normal":chan['relative_anomalous_norm'],
        "anomalous_scalar_phase":cjson(chan['phase']),
        "opposite_sign_scenario_total_c5":mjson(opposite['total']),
        "opposite_sign_scenario_not_claimed_physical":True,
        "rgbeta_matchete_full_component_basis_map_certified":False,
        "quartic_source_potential_relative_sign_verified_given_same_component_fields":True,
        "independent_one_loop_mass_eigen_matchete_matching_performed":False,
        "sequential_EFT_Wilson_matching_performed":False,
        "UV_and_EFT1_running_evaluated_on_this_benchmark":False,
        "neutrino_masses_fitted_or_predicted":False,
        "scope":"Conditional source-convention spectral one-scale continuation with native Matchete SU2 tensors; RGEs checked for completeness but not evaluated as a trajectory."
    }
    (model_dir/'certificate.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return output


def main(argv: list[str] | None = None) -> int:
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--all',action='store_true')
    group.add_argument('--model',choices=MODELS)
    ap.add_argument('--symbolic-run-id',default='all16_v1')
    ap.add_argument('--run-id',required=True)
    ap.add_argument('--output-root',type=Path,default=OUTPUT)
    ap.add_argument('--wolframscript',default='wolframscript')
    ap.add_argument('--mu2-fraction',type=float,default=0.01)
    ap.add_argument('--mu2-phase',type=float,default=0.35)
    ap.add_argument('--extra-rgbeta-real',type=float,default=0.02)
    ap.add_argument('--extra-rgbeta-imag',type=float,default=0.01)
    ap.add_argument('--continuous-run-id',default=None,
                    help='Retired option; continuous trajectory candidate runner archived')
    ns=ap.parse_args(argv)
    require(re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}',ns.run_id) is not None,
            'unsafe --run-id')
    require(re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}',ns.symbolic_run_id) is not None,
            'unsafe --symbolic-run-id')
    require(0<ns.mu2_fraction<0.45 and np.isfinite([ns.mu2_fraction,ns.mu2_phase,
          ns.extra_rgbeta_real,ns.extra_rgbeta_imag]).all(),"invalid illustrative parameters")
    sym=SYMBOLIC/ns.symbolic_run_id
    summary=verify_summary(sym)
    chosen=MODELS if ns.all else (ns.model,)
    continuous_run=None
    if ns.continuous_run_id is not None:
        ap.error('continuous trajectory candidate runner archived')
    out=ns.output_root/ns.run_id
    require(not out.exists(),"output already exists; use new --run-id: "+str(out))
    out.mkdir(parents=True)
    results=[]
    errors=[]
    for model in chosen:
        try:
            record=run_one(model,out,sym,exe=ns.wolframscript,
                           mu_fraction=ns.mu2_fraction,mu_phase=ns.mu2_phase,
                           extra=complex(ns.extra_rgbeta_real,ns.extra_rgbeta_imag),
                           continuous_run=continuous_run)
            results.append({"model":model,"status":record['status'],
                            "native_metric_factor":record['mass']['native_bilinear_coefficient'],
                            "source_SU2_prefactor":record['one_scale_kernel']['source_su2_coefficient_from_matchete'],
                            "loop_relative_scatter":record['one_scale_kernel']['coefficient_constancy_max_relative_error'],
                            "anomalous_over_normal":record['relative_anomalous_to_normal'],
                            "certificate":str(out/tag(model)/'certificate.json'),
                            "continuous_low_energy_mnu_relative_change":
                               (record.get('continuous_RG_candidate') or {}).get('relative_low_energy_mnu_change_vs_normal')})
            print(model,': checked, |anomalous|/|normal| =',
                  format(record['relative_anomalous_to_normal'],'.9g'),flush=True)
        except (ValueError,TypeError,KeyError,RuntimeError,OSError,ArithmeticError,
                np.linalg.LinAlgError) as exc:
            errors.append({"model":model,"error":f'{type(exc).__name__}: {exc}'})
            print(model,': FAILED:',str(exc),flush=True)
    report={"format":"t3-six-self-audit-summary-v1",
            "status":"CandidateSixSelfOneScaleBatchComplete" if not errors and len(results)==len(chosen)
                     else "IncompleteOrFailed",
            "models_requested":list(chosen),"models_passed":len(results),
            "models_failed":len(errors),"results":results,"errors":errors,
            "symbolic_16_model_inventory":summary,
            "triplet_component_basis_fully_mapped":False,
            "new_mass_eigenstate_Matchete_match_performed":False,
            "sequential_wilson_matching_performed":False,
            "RGE_trajectory_integrated_in_this_batch":False,
            "existing_RGE_trajectory_reused":continuous_run is not None,
            "conditional_low_energy_C5_evaluated":continuous_run is not None,
            "fitted_neutrino_mass_prediction":False}
    (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    with (out/'summary.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=['model','status','anomalous_over_normal',
                      'loop_relative_scatter','certificate','continuous_low_energy_mnu_relative_change'])
        wr.writeheader()
        wr.writerows([{k:r.get(k) for k in wr.fieldnames} for r in results])
    print('Summary:',out/'summary.json',flush=True)
    return 0 if not errors else 2



# VerifyA2BilinearNormalization independent reference
verifya2bilinearnormalization__doc = 'A(-2) Matchete/RGBeta self-bilinear mass-convention and loop-kernel audit.\n\nReads the successful 16-model symbolic export. Obtains a NEW native Matchete\nquadratic tensor in its native triplet basis. Checks the bilinear coefficient\nagainst the independent RGBeta spherical-basis real-mass decomposition.\nSeparately tests the exact one-scale Matchete C5 mass dependence against a\nthree-propagator Euclidean one-loop integral, with no fitted loop factor.\n\nUse --extra-quartic as the first argument for the independent follow-up\nanomalous-C5 audit, which requires the earlier normalization certificate.\n\nThis verifies a restricted scalar mass-convention mapping and kernel SHAPE;\nit is NOT a complete physical one-loop matching or a certified full RG map.\n\nPowerShell:\n  python -m validation.matching.scalar.VerifySixT3SelfBilinearBatch --symbolic-run-id all16_v1 --run-id a2_norm_v1\n'



import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

import mpmath as mp
import numpy as np
import sympy as sp

from Numerical.matching.mass_basis.ScalarMassBasis import SelfBilinearMassBasis, invariant_metric, parse_matchete_constant
from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5
from Lagrangian.matching.coefficients.WeinbergCoefficient import extract_one_generation_loop_kernel

ROOT = Path(__file__).resolve().parents[3]
SYM_ROOT = ROOT / 'output/studies/general_scalar_extended/complete_scalar_symbolic'
verifya2bilinearnormalization__OUTPUT = ROOT / 'output/studies/general_scalar_extended/a2_bilinear_normalization'
NATIVE = ROOT / 'validation/lagrangian/NativeUVValidation.wl'
MASS = 'muT3GeneralS2Sq'
MODEL = 'A_-2'
verifya2bilinearnormalization__FORMAT = 't3-a-minus2-bilinear-convention-and-loop-shape-v1'


def verifya2bilinearnormalization__require(test: bool, text: str) -> None:
    if not test:
        raise ValueError('A(-2) bilinear verification: ' + text)


def read(path: Path) -> dict:
    verifya2bilinearnormalization__require(path.is_file(), 'missing file ' + str(path))
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    verifya2bilinearnormalization__require(isinstance(data, dict), 'expected JSON object '+str(path))
    return data


def verifya2bilinearnormalization__sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def verify_symbolic_export(folder: Path) -> dict:
    status = read(folder / 'status.json')
    lag = read(folder / 'lagrangian.json')
    verifya2bilinearnormalization__require(status.get('status') == 'SymbolicRGExportedMatchingUnverified' and
            not status.get('errors'), 'symbolic stage not successful')
    verifya2bilinearnormalization__require(lag.get('status') == 'Success' and
            lag.get('quadratic_included') == 1 and
            lag.get('quadratic_expected') == 1 and
            lag.get('matching_performed') is False,
            'full A(-2) Lagrangian lacks the extra bilinear')
    result = {}
    for stage in ('uv', 'eft1'):
        p = folder / (stage + '_rgbeta.json')
        data = read(p)
        meta = data.get('metadata', {})
        betas = data.get('report_betas', {})
        verifya2bilinearnormalization__require(data.get('status') == 'SuccessCandidateMassBeta' and
                data.get('physical_mapping_certified') is False and
                meta.get('GeneralScalarModel') == MODEL and
                meta.get('GeneralScalarStage') == stage.upper() and
                meta.get('QuadraticKind') == 'self_s2' and
                meta.get('QuadraticMassSymbol') == MASS and
                isinstance(betas, dict) and
                {'mS1Sq','mS2Sq',MASS} <= set(betas) and
                not any('BetaTerm[' in x for x in betas.values()),
                stage + ' does not have complete candidate mass betas')
        verifya2bilinearnormalization__require(MASS in betas[MASS],
                stage + ': holomorphic mass beta unexpectedly independent of its coupling')
        result[stage] = {'beta_count': len(betas), 'mass_beta': betas[MASS],
                         'sha256': verifya2bilinearnormalization__sha(p)}
    return result


def parse_native_metric(native: dict) -> complex:
    verifya2bilinearnormalization__require(native.get('format')=='t3-a-minus2-native-bilinear-tensor-v1' and
            native.get('model')==MODEL and
            native.get('status')=='NativeMatcheteBilinearMetricExtracted' and
            native.get('native_metric_is_factor_times_identity') is True and
            native.get('mass_operator_in_full_lagrangian') is True and
            native.get('species')==['S2dag','S2dag'],
            'unexpected native Matchete tensor certificate')
    raw=native.get('native_metric_inputform')
    verifya2bilinearnormalization__require(isinstance(raw,list) and len(raw)==3 and
            all(isinstance(row,list) and len(row)==3 for row in raw),
            'native metric shape must be 3x3')
    m=np.array([[parse_matchete_constant(v) for v in row] for row in raw],dtype=complex)
    k=parse_matchete_constant(native['native_metric_factor_inputform'])
    verifya2bilinearnormalization__require(abs(k)>1e-14 and np.allclose(m,k*np.eye(3),rtol=2e-13,atol=2e-14),
            'native CG normalization disagrees with actual component tensor')
    return k


def validate_source_conventions() -> dict:
    mat = ROOT/'Lagrangian/interactions/ScalarPotential.wl'
    rgb = ROOT/'RGE/running/rgbeta/RunBetaFunctions.wl'
    a,b=mat.read_text(encoding='utf-8'),rgb.read_text(encoding='utf-8')
    # The UV interaction and RGBeta scalar potential have opposite overall sign.
    verifya2bilinearnormalization__require('"Expression" -> PlusHc[contribution]' in a and
            'contribution = coupling[] product' in a and
            re.search(r'AddScalarMass\[muT3GeneralS2Sq,\{Bar @ S2,Bar @ S2\}',b),
            'source sign/field-word contracts changed')
    verifya2bilinearnormalization__require('V2=mu2*(Bar[S])^2+h.c.' in b,
            'RGBeta declared scalar potential convention changed')
    return {'matchete_extra_bilinear_is_plus_in_lagrangian':True,
            'rgbeta_bilinear_is_plus_in_potential':True,
            'relative_sign_if_same_canonical_field_basis':-1,
            'matchete_source_sha256':verifya2bilinearnormalization__sha(mat),'rgbeta_source_sha256':verifya2bilinearnormalization__sha(rgb)}


def verify_mass_map(k: complex, m2: float, mu_rgb: complex) -> dict:
    """Match V_M=-mu_M*k*(Sdag)^2+h.c. to V_R=mu_R*C*(Sdag)^2+h.c.

    The SU(2) metric basis W obeys W.T C W = I, independently of any
    Matchete-to-RGBeta complete vertex intertwiners.
    """
    verifya2bilinearnormalization__require(m2>0 and np.isfinite(m2) and np.isfinite([mu_rgb.real,mu_rgb.imag]).all(),
            'invalid reference scalar mass')
    mu_mat = -mu_rgb/k
    basis=SelfBilinearMassBasis.build('S2',3,m2,mu_rgb)
    verifya2bilinearnormalization__require(not basis.tachyonic,'reference mass eigenstate tachyonic')
    C=invariant_metric(3)
    rng=np.random.default_rng(2602)
    max_relative=0.0
    for _ in range(20):
        r,i=rng.standard_normal((2,3))
        scalar=basis.fields(r,i)
        # In Matchete Cartesian coordinates, the field is W^dag S up to the
        # fixed intertwiners. This is a metric test, not a gauge-vertex map.
        native = basis.intertwiner.conj().T @ scalar
        native_v=(m2*np.vdot(native,native).real -
                  2*np.real(mu_mat*k*np.vdot(native, native.conjugate())))
        rgb_v=(m2*np.vdot(scalar,scalar).real+
               2*np.real(mu_rgb*(scalar.conj().T@C@scalar.conj())))
        target=basis.potential_mass_basis(r,i)
        err=max(abs(native_v-rgb_v),abs(rgb_v-target))/max(1,abs(target))
        max_relative=max(max_relative,float(err))
        verifya2bilinearnormalization__require(err<2e-12,'Lagrangian/potential bilinear tensor map mismatch')
    return {'matchete_bilinear_cg_factor': {'real':k.real,'imag':k.imag},
            'mass_map_in_matchete_native_metric_convention':
                'mu_RGBeta = -k_native * mu_Matchete',
            'matchete_mass_parameter_gev2':{'real':mu_mat.real,'imag':mu_mat.imag},
            'rgbeta_mass_parameter_gev2':{'real':mu_rgb.real,'imag':mu_rgb.imag},
            'masses_squared_gev2':list(basis.eigen_masses_squared),
            'mass_splitting_squared_gev2':4*abs(mu_rgb),
            'potential_max_relative_error':max_relative,
            'spherical_triplet_metric_matches_declared_real_basis':True,
            'full_matchete_rgbeta_gauge_vertex_map_certified':False}


def integral_triangle(mf: float, ms1: float, ms2: float) -> mp.mpf:
    """Four-dimensional Euclidean scalar triangle ∫_0∞ t dt/∏(t+m_i²).

    No universal numerical prefactor: this is compared by ratios only.
    """
    with mp.workdps(48):
        s=mp.mpf(str(mf))**2
        b=(mp.mpf(str(ms1))/mp.mpf(str(mf)))**2
        c=(mp.mpf(str(ms2))/mp.mpf(str(mf)))**2
        f=lambda t: t/((t+1)*(t+b)*(t+c))
        return +(mp.quad(f,[0,mp.mpf('0.001'),mp.mpf('0.1'),1,10,mp.inf])/s)


def check_one_scale_loop_shape(source: Path, mf: float, ms1: float,
                               masssq_plus: float, masssq_minus: float) -> dict:
    """An independent mass-ratio check using the saved Matchete source itself."""
    verifya2bilinearnormalization__require(source.is_file(),'missing one-scale Matchete C5 coefficient '+str(source))
    raw=source.read_text(encoding='utf-8-sig')
    verifya2bilinearnormalization__require(all(token in raw for token in ('Coupling[MF,','Coupling[MS1,',
            'Coupling[MS2,','Coupling[lambdaT3,','Coupling[y1,','Coupling[y2,')),
            'incorrect one-scale source')
    expr=parse_matchete_c5(raw)
    k=extract_one_generation_loop_kernel(expr)
    MF,MS1,MS2,lam,hbar=(sp.Symbol(n) for n in
                           ('MF','MS1','MS2','lambdaT3','hbar'))
    verifya2bilinearnormalization__require(k.free_symbols <= {MF,MS1,MS2,lam,hbar},
            'unsupported Matchete loop kernel symbols '+str(k.free_symbols))
    f=sp.lambdify((MF,MS1,MS2,lam,hbar),k,'mpmath')
    with mp.workdps(45):
        def eval_source(ms2):
            return mp.mpc(f(mp.mpf(str(mf)),mp.mpf(str(ms1)),
                            mp.mpf(str(ms2)),1,1))
        vals=[eval_source(math.sqrt(masssq_plus)),
              eval_source(math.sqrt(masssq_minus)),
              eval_source(math.sqrt((masssq_plus+masssq_minus)/2))]
        ints=[integral_triangle(mf,ms1,math.sqrt(masssq_plus)),
              integral_triangle(mf,ms1,math.sqrt(masssq_minus)),
              integral_triangle(mf,ms1,math.sqrt((masssq_plus+masssq_minus)/2))]
        verifya2bilinearnormalization__require(all(abs(z)>mp.mpf('1e-80') for z in vals) and
                all(abs(z)>mp.mpf('1e-80') for z in ints),
                'zero source or independent loop integral')
        ratios=[vals[i]/vals[2] for i in (0,1)]
        exact=[ints[i]/ints[2] for i in (0,1)]
        errors=[float(abs(ratios[i]-exact[i])) for i in (0,1)]
        verifya2bilinearnormalization__require(max(errors)<2e-9,
                'Matchete one-loop source scalar-mass response does not match independent loop integral')
        return {'status':'OneScaleLoopMassDependenceRatioChecked',
                'mass_response_ratios_matchete':[
                    {'real':float(z.real),'imag':float(z.imag)} for z in ratios],
                'mass_response_ratios_integral':[float(z) for z in exact],
                'maximum_relative_ratio_error':max(errors),
                'unit_normal_kernel_over_center':{'real':float(((ratios[0]+ratios[1])/2).real),
                                                   'imag':float(((ratios[0]+ratios[1])/2).imag)},
                'unit_anomalous_spectral_difference_over_center':{
                    'real':float(((ratios[0]-ratios[1])/2).real),
                    'imag':float(((ratios[0]-ratios[1])/2).imag)},
                'source_sha256':verifya2bilinearnormalization__sha(source),
                'full_one_loop_matchete_mass_eigen_matching_performed':False}


def verifya2bilinearnormalization__main() -> int:
    p=argparse.ArgumentParser(description=verifya2bilinearnormalization__doc)
    p.add_argument('--symbolic-run-id',default='all16_v1')
    p.add_argument('--run-id',required=True)
    p.add_argument('--output-root',type=Path,default=verifya2bilinearnormalization__OUTPUT)
    p.add_argument('--wolframscript',default='wolframscript')
    p.add_argument('--mu2-fraction',type=float,default=.01)
    p.add_argument('--mu2-phase',type=float,default=.35)
    args=p.parse_args()
    verifya2bilinearnormalization__require(bool(re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}',args.run_id)),
            'unsafe run id')
    verifya2bilinearnormalization__require(math.isfinite(args.mu2_fraction) and 0<args.mu2_fraction<.45 and
            math.isfinite(args.mu2_phase), 'invalid mass-splitting parameters')
    out=args.output_root/args.run_id
    verifya2bilinearnormalization__require(not out.exists(),'output already exists: use a fresh --run-id')
    folder=SYM_ROOT/args.symbolic_run_id/'A_m2'
    beta=verify_symbolic_export(folder)
    conventions=validate_source_conventions()
    config=read(ROOT/'configs/benchmarks/T3_dS1_1_dS2_3_dF_2_alpha_m2.json')
    ordinary=config['base_state']['ordinary']
    m2=float(ordinary['mS2Sq'])
    mu_rgb=complex(args.mu2_fraction*m2*math.cos(args.mu2_phase),
                   args.mu2_fraction*m2*math.sin(args.mu2_phase))
    source=ROOT/'output/hypercharge/T3_A_alpha_m2/data/c5_coefficient.txt'
    # Before invoking Wolfram, check loop source is nontrivial and mass sensitive.
    loop=check_one_scale_loop_shape(source,1e5,math.sqrt(float(ordinary['mS1Sq'])),
                                    m2+2*abs(mu_rgb),m2-2*abs(mu_rgb))
    verifya2bilinearnormalization__require(NATIVE.is_file(),'missing native tensor Wolfram helper')
    out.mkdir(parents=True)
    native_path=out/'native_matchete_bilinear.json'
    env=os.environ.copy()
    env['T3_EXPERIMENTAL_GENERAL_QUADRATICS']='1'
    env['T3_EXPERIMENTAL_GENERAL_QUARTICS']='1'
    proc=subprocess.run([args.wolframscript,'-file',str(NATIVE),'legacy-a2',str(native_path)],
                        cwd=ROOT,env=env,capture_output=True,text=True,check=False)
    (out/'native_matchete.log').write_text(proc.stdout+'\n'+proc.stderr,encoding='utf-8')
    verifya2bilinearnormalization__require(proc.returncode==0 and native_path.is_file(),
            'Matchete native CG extraction failed: '+proc.stdout[-1200:]+proc.stderr[-1200:])
    native=read(native_path)
    k=parse_native_metric(native)
    mass=verify_mass_map(k,m2,mu_rgb)
    report={'format':verifya2bilinearnormalization__FORMAT,
            'status':'A2NativeBilinearMassMapAndOneScaleKernelShapeChecked',
            'symbolic_run_id':args.symbolic_run_id,
            'model':MODEL,
            'input_reference_fitted_mass_squared_gev2':m2,
            'beta_exports':beta,
            'source_conventions':conventions,
            'mass_basis':mass,
            'mass_dependent_one_scale_kernel':loop,
            'native_matchete_certificate_sha256':verifya2bilinearnormalization__sha(native_path),
            'native_tensor_source':native_path.as_posix(),
            'scope':'Native Matchete self-pair metric, declared RGBeta spherical mass convention, source-level opposite Lagrangian/potential sign, and one-scale scalar-mass response. No complete physical CG intertwiners or matched bilinear C5 derivation.',
            'physical_matchete_rgbeta_entire_vertex_map_certified':False,
            'independent_one_loop_mass_eigenstate_matching_performed':False,
            'complete_sequential_EFT_matching_performed':False,
            'existing_benchmarks_changed':False}
    (out/'certificate.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('A(-2) native Matchete metric factor:',k)
    print('Mass-squared eigenvalues (GeV^2):',mass['masses_squared_gev2'])
    print('Independent one-scale C5 loop ratio error:',loop['maximum_relative_ratio_error'])
    print('Report:',out/'certificate.json')
    print('NOTE: full mass-eigenstate C5 matching remains uncertified.')
    return 0




# Second stage: one-scale anomalous quartic amplitude audit.
INPUT_ROOT = ROOT / 'output/studies/general_scalar_extended/a2_bilinear_normalization'
OUTPUT_ROOT = ROOT / 'output/studies/general_scalar_extended/a2_extra_quartic_c5'
MAT_QUARTIC = 'lambdaT3ExtraQ020101I1'
RGB_QUARTIC = 'lambdaT3GeneralQ020101I1'
ANOMALOUS_FORMAT = 't3-a-minus2-native-anomalous-c5-one-scale-audit-v1'


def anomalous_require(ok: bool, reason: str) -> None:
    if not ok:
        raise ValueError('A(-2) anomalous C5 audit: ' + reason)


def anomalous_read(path: Path) -> dict:
    anomalous_require(path.is_file(), 'missing '+str(path))
    obj = json.loads(path.read_text(encoding='utf-8-sig'))
    anomalous_require(isinstance(obj, dict), 'not an object: '+str(path))
    return obj


def digest(path: Path) -> str:
    return sha256(Path(path).read_bytes()).hexdigest()


def complex_object(z: complex) -> dict:
    z = complex(z)
    anomalous_require(np.isfinite([z.real, z.imag]).all(), 'nonfinite complex output')
    return {'real': float(z.real), 'imag': float(z.imag)}


def matrix_object(mat: np.ndarray) -> dict:
    mat = np.asarray(mat, dtype=complex)
    anomalous_require(mat.shape == (3, 3) and np.isfinite(mat).all(), 'nonfinite or non-3x3 C5')
    return {'real': mat.real.tolist(), 'imag': mat.imag.tolist(),
            'frobenius_norm': float(np.linalg.norm(mat))}


def decode_complex(raw: dict, shape: tuple[int, ...]) -> np.ndarray:
    anomalous_require(isinstance(raw, dict) and set(raw) == {'real', 'imag'}, 'complex matrix serialization')
    a = np.asarray(raw['real'], dtype=float) + 1j*np.asarray(raw['imag'], dtype=float)
    anomalous_require(a.shape == shape and np.isfinite(a).all(), 'complex matrix shape/finite')
    return a


def normalized_error(x: np.ndarray, y: np.ndarray) -> float:
    a, b = np.asarray(x, dtype=complex), np.asarray(y, dtype=complex)
    anomalous_require(a.shape == b.shape, 'comparison shape mismatch')
    scale = max(float(np.linalg.norm(a)),float(np.linalg.norm(b)))
    anomalous_require(scale > 0 and np.isfinite(scale), 'comparison has zero/nonfinite scale')
    return float(np.linalg.norm(a-b)/scale)


def matching_channels(plus: np.ndarray, minus: np.ndarray, *,
                      lambda_t3: complex, lambda_rgbeta: complex,
                      mu_rgbeta: complex, tensor_ratio: complex) -> tuple[np.ndarray,np.ndarray]:
    """One-scale normal and anomalous C5 from exact mass eigenpropagators.

    Q_mat = Hdag Hdag S1dag S2dag, so its H H conjugate has lambda_mat*.
    With L_mat=+lambda_mat Q+h.c. and L_RGBeta=-lambda_rgb Q+h.c.,
    lambda_mat=-lambda_rgb ONLY after identifying the scalar components.
    The A(-2) anomalous <S2 S2> propagator carries mu/|mu|.
    """
    p, m = np.asarray(plus,dtype=complex),np.asarray(minus,dtype=complex)
    anomalous_require(p.shape == m.shape == (3,3) and np.isfinite(p).all() and np.isfinite(m).all(),
            'invalid split kernels')
    for name,z in [('lambdaT3',lambda_t3),('extra quartic',lambda_rgbeta),('mu2',mu_rgbeta),('ratio',tensor_ratio)]:
        anomalous_require(np.isfinite([complex(z).real,complex(z).imag]).all(), name+' nonfinite')
    phase = complex(mu_rgbeta)/abs(mu_rgbeta) if mu_rgbeta else 0j
    lambda_mat = -complex(lambda_rgbeta)
    normal = complex(lambda_t3)*0.5*(p+m)
    anomalous = lambda_mat.conjugate()*phase*complex(tensor_ratio)*0.5*(p-m)
    for name,x in [('normal',normal),('anomalous',anomalous)]:
        anomalous_require(np.allclose(x,x.T,rtol=3e-12,atol=1e-28),name+' C5 not symmetric')
    return normal,anomalous


def direct_spectral_propagators(p2: float, m_plus_sq: float, m_minus_sq: float,
                                mu2: complex) -> tuple[complex,complex]:
    """Trace-normal and metric-stripped anomalous propagators (A(-2))."""
    anomalous_require(min(p2,m_plus_sq,m_minus_sq)>=0 and p2+m_plus_sq>0 and p2+m_minus_sq>0,
            'invalid Euclidean propagator masses')
    q1,q2=1/(p2+m_plus_sq),1/(p2+m_minus_sq)
    phase=complex(mu2)/abs(mu2) if mu2 else 0j
    return 0.5*(q1+q2),0.5*phase*(q1-q2)


def scalar_triangle(mf: float, ms1_sq: float, ms2_sq: float) -> mp.mpf:
    """Independent positive Euclidean loop ∫dt t/[(t+MF²)(t+m1²)(t+m2²)]."""
    anomalous_require(all(math.isfinite(float(x)) and float(x)>0 for x in (mf,ms1_sq,ms2_sq)),
            'nonpositive integral masses')
    with mp.workdps(65):
        m=mp.mpf(str(mf)); a=mp.mpf(str(ms1_sq))/m**2; b=mp.mpf(str(ms2_sq))/m**2
        f=lambda t: t/((t+1)*(t+a)*(t+b))
        return +(mp.quad(f,[0,mp.mpf('0.00001'),mp.mpf('0.001'),mp.mpf('0.1'),1,10,mp.inf])/m**2)


def test_source_kernel_absolute(source: Path, mf: np.ndarray, m1sq: float,
                                eigen_sq: tuple[float,float]) -> tuple[np.ndarray,np.ndarray,dict]:
    """Compare the *absolute* Matchete one-loop kernel to a finite integral.

    For A(-2), stripping both Yukawas and setting lambdaT3=1 gives
      K(M,m1,m2) = -(2/sqrt(3))*hbar*M*J(M,m1,m2).
    The -2/sqrt(3) is from the source CG algebra, not a fitted factor.
    """
    from Lagrangian.matching.coefficients.WeinbergCoefficient import parse_matchete_c5
    from Lagrangian.matching.coefficients.WeinbergCoefficient import extract_one_generation_loop_kernel
    raw=Path(source).read_text(encoding='utf-8-sig')
    anomalous_require(all(x in raw for x in ('Coupling[MF,','Coupling[MS1,','Coupling[MS2,',
               'Coupling[lambdaT3,','Coupling[y1,','Coupling[y2,')), 'invalid mass-dependent one-scale source')
    expr=extract_one_generation_loop_kernel(parse_matchete_c5(raw))
    names=('MF','MS1','MS2','lambdaT3','hbar')
    syms=tuple(sp.Symbol(s) for s in names)
    anomalous_require(expr.free_symbols <= set(syms) and all(s in expr.free_symbols for s in
            (sp.Symbol('MF'),sp.Symbol('MS1'),sp.Symbol('MS2'),sp.Symbol('lambdaT3'))),
            'wrong symbolic Matchete kernel')
    fn=sp.lambdify(syms,expr,modules='mpmath')
    plus,minus=[],[]
    checks=[]
    with mp.workdps(65):
        hbar=1/(16*mp.pi**2)
        ms1=mp.sqrt(mp.mpf(str(m1sq)))
        for r,mass in enumerate(mf):
            for state,m2sq,arr in [('plus',eigen_sq[0],plus),('minus',eigen_sq[1],minus)]:
                m=mp.mpf(str(float(mass)))
                ms2=mp.sqrt(mp.mpf(str(m2sq)))
                got=mp.mpc(fn(m,ms1,ms2,1,hbar))
                expected=-2/mp.sqrt(3)*hbar*m*scalar_triangle(float(mass),m1sq,m2sq)
                err=abs(got-expected)/max(abs(got),abs(expected))
                anomalous_require(err<mp.mpf('2e-9'),f'absolute C5 source/integral disagrees at heavy {r}, {state}: {mp.nstr(err,6)}')
                anomalous_require(abs(got.imag)<mp.mpf('1e-28')*max(abs(got),mp.mpf('1e-90')),
                        'unexpected imaginary one-scale source with real masses')
                arr.append(float(got.real))
                checks.append({'heavy_generation':r+1,'mass_gev':float(mass),'split_state':state,
                               'source_coefficient_gev_inv':float(got.real),
                               'integral_coefficient_gev_inv':float(expected),
                               'relative_error':float(err)})
    return np.asarray(plus),np.asarray(minus),{
        'identity':'K=-2/sqrt(3) * hbar * MF * integral_0^infty[t dt/((t+MF^2)(t+MS1^2)(t+MS2^2))]',
        'full_absolute_coefficient_not_fitted':True,
        'maximum_relative_error':max(x['relative_error'] for x in checks),
        'checks':checks,
        'source_sha256':digest(source)}


def verifya2bilinearnormalization__lift_flavour(unit_weights: np.ndarray, y1: np.ndarray, y2: np.ndarray) -> np.ndarray:
    """The source one-loop coefficient lifted with three nondegenerate MF_r."""
    w=np.asarray(unit_weights,dtype=complex)
    anomalous_require(w.shape==(3,) and y1.shape==y2.shape==(3,3),'heavy flavour dimensions')
    a,b=y1.conjugate(),y2.conjugate()
    result=(a*w)@b.T+(b*w)@a.T
    anomalous_require(np.all(np.isfinite(result)) and np.allclose(result,result.T,rtol=1e-12,atol=1e-26),
            'flavour-lifted C5 not finite/symmetric')
    return result


def verify_native_tensors(root: Path) -> dict:
    from validation.matching.scalar.SpectralReference import tensor_ratio
    stage=root/'output/general_t3_stage22/matchete_tensors.json'
    group=root/'output/group_factors/T3_A_uv_cg_registry.json'
    obj=tensor_ratio(anomalous_read(stage),anomalous_read(group),MODEL,1,3)
    ratio=complex(obj['ratio'])
    anomalous_require(abs(ratio-1)<2e-12 and obj['relative_tensor_residual']<2e-12 and
            obj['native_self_metric_residual']<2e-12 and
            obj['matchete_extra_symbol']==MAT_QUARTIC and
            obj['rgbeta_extra_symbol']==RGB_QUARTIC,
            'native Matchete anomalous tensor is not exactly the T3 CG')
    return {'native_ratio':complex_object(ratio),
            'native_relative_tensor_residual':obj['relative_tensor_residual'],
            'native_metric_residual':obj['native_self_metric_residual'],
            'matchete_extra_quartic':MAT_QUARTIC, 'rgbeta_extra_quartic':RGB_QUARTIC,
            'source_sha256':{'stage22':digest(stage),'group_CG':digest(group)},
            'matchete_to_rgbeta_triplet_component_intertwiner_certified':False}


def verify_quartic_source_contract(root: Path) -> dict:
    registry=root/'RGE/running/rgbeta/QuarticRegistry.json'
    extra=(anomalous_read(registry)['models'][MODEL]['new_rgbeta_symbols'])
    rows=[x for x in extra if x.get('name')==RGB_QUARTIC]
    anomalous_require(len(rows)==1 and rows[0].get('fields')==[
            'Bar @ H','Bar @ H','Bar @ S1','Bar @ S2'] and
            rows[0].get('matchete_basis_name')=='lambdaT3ExtraQ020101I#' and
            rows[0].get('mapping_status')=='NotNormalised',
            'RGBeta quartic field word/registry changed')
    mat=root/'Lagrangian/interactions/ScalarPotential.wl'
    a=mat.read_text(encoding='utf-8')
    anomalous_require('"Expression" -> PlusHc[contribution]' in a and
            'contribution = coupling[] product' in a,
            'native Matchete quartic sign changed')
    rgb_logic=root/'validation/conventions/couplings/portal_normalisation.py'
    b=rgb_logic.read_text(encoding='utf-8')
    anomalous_require('RGBETA_MBL_EQUATION' in b and 'L contains - sum_couplings' in b,
            'RGBeta potential/Lagrangian convention provenance unavailable')
    return {
        'matchete_field_monomial':'Hdag Hdag S1dag S2dag',
        'rgbeta_field_monomial':'Hdag Hdag S1dag S2dag',
        'native_matchete_lagrangian':'+ lambdaMat * Q + h.c.',
        'rgbeta_lagrangian_convention':'- lambdaRGB * Q + h.c.',
        'conditional_coefficient_mapping':'lambdaMat = -lambdaRGB (when component fields/intertwiners and tensor normalization align)',
        'hermitian_conjugation':'HH channel uses conjugate(lambdaMat)',
        'relative_sign_in_same_component_basis':-1,
        'triplet_component_basis_map_certified':False,
        'sha256':{'registry':digest(registry),'matchete_builder':digest(mat),
                  'rgbeta_convention_source':digest(rgb_logic)}}


def verify_prerequisite(path: Path) -> tuple[dict, complex,tuple[float,float]]:
    o=anomalous_read(path)
    anomalous_require(o.get('status')=='A2NativeBilinearMassMapAndOneScaleKernelShapeChecked' and
            o.get('model')==MODEL and
            o.get('physical_matchete_rgbeta_entire_vertex_map_certified') is False and
            o.get('independent_one_loop_mass_eigenstate_matching_performed') is False,
            'A(-2) normalization prerequisite not valid')
    mass=o.get('mass_basis',{})
    mu=mass.get('rgbeta_mass_parameter_gev2',{})
    anomalous_require(set(mu)=={'real','imag'},'missing RGBeta mu2 in certificate')
    z=complex(float(mu['real']),float(mu['imag']))
    v=mass.get('masses_squared_gev2',[])
    anomalous_require(len(v)==2,'missing split eigenvalues')
    eigen=tuple(float(x) for x in v)
    m2=float(o['input_reference_fitted_mass_squared_gev2'])
    anomalous_require(z!=0 and min(eigen)>0 and
            np.allclose(eigen,[m2+2*abs(z),m2-2*abs(z)],rtol=2e-12,atol=1e-8) and
            o['source_conventions']['relative_sign_if_same_canonical_field_basis']==-1 and
            o['mass_dependent_one_scale_kernel']['maximum_relative_ratio_error']<2e-9,
            'prerequisite mass split/convention/loop check changed')
    return o,z,eigen


def anomalous_main() -> int:
    ap=argparse.ArgumentParser(description="A(-2) native-tensor and absolute one-scale anomalous-C5 audit (requires the prior normalization certificate).")
    ap.add_argument('--normalization-run-id',default='a2_norm_v1')
    ap.add_argument('--run-id',required=True)
    ap.add_argument('--output-root',type=Path,default=OUTPUT_ROOT)
    ap.add_argument('--extra-rgbeta-real',type=float,default=0.02,
                    help='Illustrative dimensionless extra quartic; NOT a fitted value')
    ap.add_argument('--extra-rgbeta-imag',type=float,default=0.01)
    args=ap.parse_args()
    anomalous_require(bool(re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}',args.run_id)), 'unsafe run ID')
    anomalous_require(all(math.isfinite(x) and abs(x)<=4*math.pi for x in
                (args.extra_rgbeta_real,args.extra_rgbeta_imag)), 'invalid extra quartic')
    output=args.output_root/args.run_id
    anomalous_require(not output.exists(), 'output exists; use a new --run-id: '+str(output))
    prerequisite=INPUT_ROOT/args.normalization_run_id/'certificate.json'
    old,mu,eigen=verify_prerequisite(prerequisite)
    tensor=verify_native_tensors(ROOT)
    contract=verify_quartic_source_contract(ROOT)
    cfg=ROOT/'configs/benchmarks/T3_dS1_1_dS2_3_dF_2_alpha_m2.json'
    ordinary=anomalous_read(cfg)['base_state']['ordinary']
    MF=decode_complex(ordinary['MF'],(3,3))
    anomalous_require(np.allclose(MF,np.diag(np.diag(MF)),rtol=0,atol=1e-10) and
            np.allclose(np.diag(MF).imag,0,rtol=0,atol=1e-10) and
            np.all(np.diag(MF).real>0),'benchmark MF not positive and diagonal')
    masses=np.diag(MF).real
    y1=decode_complex(ordinary['y1'],(3,3))
    y2=decode_complex(ordinary['y2'],(3,3))
    anomalous_require(np.isclose(float(ordinary['mS2Sq']),sum(eigen)/2,rtol=1e-12),
            'benchmark mass differs from bilinear prerequisite')
    lam=ordinary['lambdaT3'];lam=complex(float(lam['real']),float(lam['imag']))
    lam_extra=complex(args.extra_rgbeta_real,args.extra_rgbeta_imag)
    source=ROOT/'output/hypercharge/T3_A_alpha_m2/data/c5_coefficient.txt'
    wp,wm,integrals=test_source_kernel_absolute(source,masses,float(ordinary['mS1Sq']),eigen)
    kp=verifya2bilinearnormalization__lift_flavour(wp,y1,y2)
    km=verifya2bilinearnormalization__lift_flavour(wm,y1,y2)
    normal,anomalous=matching_channels(kp,km,lambda_t3=lam,
              lambda_rgbeta=lam_extra,mu_rgbeta=mu,tensor_ratio=1+0j)
    # Construct a completely independent direct Euclidean three-propagator
    # evaluation with the exact A(-2) -2/sqrt(3) group prefactor.
    prefactor=-2/math.sqrt(3)/(16*math.pi**2)
    jplus=np.array([prefactor*float(m)*float(scalar_triangle(float(m),float(ordinary['mS1Sq']),eigen[0]))
                    for m in masses])
    jminus=np.array([prefactor*float(m)*float(scalar_triangle(float(m),float(ordinary['mS1Sq']),eigen[1]))
                     for m in masses])
    n2,a2=matching_channels(verifya2bilinearnormalization__lift_flavour(jplus,y1,y2),verifya2bilinearnormalization__lift_flavour(jminus,y1,y2),
                        lambda_t3=lam,lambda_rgbeta=lam_extra,mu_rgbeta=mu,tensor_ratio=1)
    errors={'normal_C5':normalized_error(normal,n2),'anomalous_C5':normalized_error(anomalous,a2)} if abs(lam_extra)>0 else {
            'normal_C5':normalized_error(normal,n2),'anomalous_C5':None}
    anomalous_require(errors['normal_C5']<2e-9 and
            (errors['anomalous_C5'] is None or errors['anomalous_C5']<2e-9),
            'absolute normal/anomalous C5 does not agree with independent integral')
    # Cross-check expected zero limits and actual scalar propagator phase.
    n0,a0=matching_channels(kp,km,lambda_t3=lam,
              lambda_rgbeta=lam_extra,mu_rgbeta=0,tensor_ratio=1)
    anomalous_require(np.linalg.norm(a0)==0 and np.array_equal(n0,normal), 'zero-mu limit failed')
    _,p_anomalous=direct_spectral_propagators(3e6,eigen[0],eigen[1],mu)
    expected_phase=mu/abs(mu)
    anomalous_require(abs(p_anomalous-0.5*expected_phase*(1/(3e6+eigen[0])-1/(3e6+eigen[1])))<1e-19,
            'anomalous propagator phase wrong')
    ratio=float(np.linalg.norm(anomalous)/np.linalg.norm(normal)) if np.linalg.norm(normal)>0 else None
    output.mkdir(parents=True)
    result={
        'format':ANOMALOUS_FORMAT,
        'status':'A2NativeTensorAndConditionalOneScaleAnomalousC5Checked',
        'model':MODEL,
        'scope':'Native Matchete tensor contraction + source convention + full absolute one-scale mass-dependent loop coefficient and three-flavour C5. Matchete/RGBeta triplet component map and sequential Wilson matching remain unverified.',
        'input_sha256':{'normalization_certificate':digest(prerequisite),'reference_benchmark':digest(cfg),'one_scale_C5':digest(source),'verification_script':digest(Path(__file__))},
        'native_tensor':tensor,'quartic_convention':contract,
        'mu2_rgbeta_gev2':complex_object(mu),
        'extra_quartic_rgbeta_illustrative':complex_object(lam_extra),
        'extra_quartic_matchete_conditional':complex_object(-lam_extra),
        'lambdaT3_benchmark':complex_object(lam),
        'heavy_masses_benchmark_gev':masses.tolist(),
        'mass_squared_plus_minus_gev2':list(eigen),
        'absolute_one_scale_loop':integrals,
        'unit_c5_plus':matrix_object(kp),
        'unit_c5_minus':matrix_object(km),
        'normal_one_scale_c5':matrix_object(normal),
        'anomalous_one_scale_c5':matrix_object(anomalous),
        'combined_one_scale_c5':matrix_object(normal+anomalous),
        'anomalous_over_normal_norm':ratio,
        'independent_integral_relative_errors':errors,
        'matching_phase_formula':'deltaC5 = -conj(lambdaRGBeta_extra) * (mu2/abs(mu2)) * (K_plus-K_minus)/2, conditional on a unit RGBeta<->Matchete tensor map',
        'full_native_matchete_mass_eigenstate_matching_performed':False,
        'full_rgbeta_matchete_triplet_component_map_certified':False,
        'full_sequential_eft_wilson_matching_performed':False,
        'physical_full_general_scalar_prediction':False,
        'benchmark_was_modified':False,
    }
    target=output/'certificate.json'
    target.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('A(-2) native Matchete tensor ratio:',tensor['native_ratio'])
    print('Source-vs-independent absolute one-scale C5 max relative error:',integrals['maximum_relative_error'])
    print('Anomalous/normal C5 norm (illustrative extra quartic):',ratio)
    print('Report:',target)
    print('NOT CERTIFIED: RGBeta triplet basis mapping and full sequential Wilson matching.')
    return 0





def _v59_entry_VerifyA2BilinearNormalization():
    if len(sys.argv)>1 and sys.argv[1]=="--extra-quartic":
        sys.argv.pop(1)
        raise SystemExit(anomalous_main())
    raise SystemExit(verifya2bilinearnormalization__main())


if __name__=='__main__':
    raise SystemExit(main())

