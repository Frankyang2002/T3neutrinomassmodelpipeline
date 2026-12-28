"""Regression contracts for the streamlined native entry points.

These static checks do not certify live Matchete matching. The optional numeric
Wolfram evaluator regression runs without Matchete when wolframscript exists.
"""
from common.MatchingSource import matching_source, matching_source_digest
from pathlib import Path
import json
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
LAG = ROOT / "Lagrangian" / "matching"

def test_merged_native_sources_have_distinct_modes():
    mixed = matching_source(LAG / "Thresholds.wl") + (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    assert 'fermionFirst = MemberQ[{"fermion-tree","fermion-loop"}, matchingMode];' in mixed
    assert mixed.count("T3MEPerform[] := Module[") == 1
    assert mixed.count("T3MEBuildNativeTopology[] := Module[") == 1
    assert 'Mass->{Light,MSX}' in mixed and 'Mass->{Light,MSY}' in mixed
    assert 'Mass->{Heavy,MSX}' in mixed and 'Mass->{Heavy,MSY}' in mixed
    assert 'If[matchingMode === "basis",' in mixed
    assert 'If[matchingMode === "fermion-tree",' in mixed
    assert 'matchingResult["EOMEFT"]' in mixed
    diagnostic = mixed + (ROOT / "validation/lagrangian/MixedThresholdDiagnostics.wl").read_text(encoding="utf-8")
    assert diagnostic.count("T3MEScalarThresholdPerform[] := Module[") == 2
    assert diagnostic.count("T3MEBuildNativeTopology[] := Module[") == 1
    assert 'matchingMode === "joint",' in diagnostic
    assert 'If[diagnosticMode === "fresh-x",' in diagnostic
    assert 'If[diagnosticMode === "xy",' in diagnostic
    assert 'If[diagnosticMode === "native-cg",' in diagnostic
    assert 'If[MemberQ[{"residual","native-cg","fresh-x"}, diagnosticMode]' in diagnostic
    assert 'DiagnosticModeUnexpectedlyReachedYMatching' in diagnostic
    assert 'physical_sequential_matching_certified"->False' in diagnostic

def test_unified_fresh_child_gate():
    # The old pilot-specific source gate was retired with that study.
    # Keep the generic fresh-kernel transport and contraction checks.
    launcher = matching_source(LAG / "RunMatching.wl")
    assert launcher.count('RunFreshThresholdStage[\n') >= 1
    child = matching_source(LAG / "RunThresholdStage.wl")
    assert child.count('DefineCoupling[T3EFT1W12, Indices -> {Flavor, Flavor}') == 1
    assert 'If[contractedWilsonMode,' in child
    assert 'T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_]' not in launcher
    diag = (ROOT / 'validation/matching/self_bilinear/PartialHardSoftMatching.wl').read_text()
    assert 'T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_]' in diag
    assert '$T3MatchingSourceDirectory' in launcher


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_single_c5_evaluator_both_modes(tmp_path):
    expr = tmp_path / "c5.txt"
    expr.write_text("2 Coupling[y1] Coupling[y2] + 3 Coupling[y1] Coupling[y2Conj]", encoding="utf-8")
    for mode, points in (
        ("selected", [{"index": 0, "channel": channel, "couplings": {}} for channel in ("y2", "y2Conj")]),
        ("all", [{"index": 0, "couplings": {}}]),
    ):
        inp = tmp_path / f"{mode}.json"
        out = tmp_path / f"{mode}_result.json"
        inp.write_text(json.dumps({"points": points, "hbar_value": 1.0, "evaluation_mode": mode}))
        proc = subprocess.run(["wolframscript", "-file", str(ROOT / "Numerical" / "sources" / "EvaluateC5.wl"),
                               str(expr), str(inp), str(out)], capture_output=True, text=True,
                              timeout=120, cwd=ROOT)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        result = json.loads(out.read_text())
        assert all(item["ok"] for item in result["results"])
        assert sorted(complex(item["real"], item["imag"]).real for item in result["results"]) == [2.0, 3.0]


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_common_mass_and_wilson_algebra(tmp_path):
    """Use inert native-style heads to test the extracted Wolfram rules."""
    basis = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    source = (ROOT / "validation/matching/self_bilinear/PartialHardSoftMatching.wl").read_text()
    helper = source.split("(* Common exact tree-level indexed-F flavour contraction.",1)[1].split("(* END_TREE_WILSON_CONTRACTION *)",1)[0]
    helper = "(* Common exact tree-level indexed-F flavour contraction." + helper
    script = tmp_path / "common_algebra.wl"
    script.write_text(basis + "\n" + helper + r'''
r=Index[r0,NFlavor]; p=Index[p0,Flavor]; q=Index[q0,Flavor];
base=3 Coupling[y1,{p,r},0] Coupling[y2,{q,r},0]/Coupling[MF,{r},0];
extra=5 Coupling[y1,{p,r},0] Coupling[y2Conj,{q,r},0]/Coupling[MF,{r},0];
got=T3ContractTreeWilson[base+extra,2,Function[msg,Print[msg];Exit[2]]];
expected=3 Coupling[T3EFT1W12,{p,q},0]+5 Coupling[T3EFT1WExtra,{p,q},0];
If[got["expression"]=!=expected || got["counts"]=!=<|"baseline"->1,"extra"->1|>,Exit[3]];
If[T3ContractTreeWilson[extra,0,Function[msg,Null]]=!= $Failed,Exit[4]];
old=Field[NewScalar2,Scalar,{Index[i,T3BSMd3]},{}];
expectedRotation=(Field[T3Scalar2Minus,Scalar,{Index[i,T3BSMd3]},{}]+
 I Field[T3Scalar2Plus,Scalar,{Index[i,T3BSMd3]},{}])/Sqrt[2];
If[(old /. T3SelfBasisRotationRules[2]) =!= expectedRotation,Exit[5]];
part=T3MESeparateSourceInteractions[2 y1[]+3 y2[]+4 z[],{y1,y2}];
If[part["Selected"]=!=2 y1[]+3 y2[] || part["RemainingInteractions"]=!=4 z[] || part["SourceTermCount"]=!=2,Exit[6]];
If[T3MESeparateSourceInteractions[2 y1[],{y1,y2}]=!=$Failed,Exit[7]];
If[T3MESeparateSourceInteractions[2 y1[],{y1},True]=!=$Failed,Exit[8]];
project=T3MEExactTensorProjection[{{0,2},{-2,0}},{{0,1},{-1,0}}];
If[project["Factor"]=!=2 || !TrueQ[project["Exact"]],Exit[9]];
If[T3MEExactTensorProjection[{{1,0},{0,1}},{{0,0},{0,0}}]=!=$Failed,Exit[10]];
If[TrueQ[T3MEExactTensorProjection[{{1,0},{0,1}},{{0,1},{-1,0}}]["Exact"]],Exit[11]];
Print["Common native-style inert algebra passed"];Exit[0];
''', encoding="utf-8")
    proc = subprocess.run(["wolframscript", "-file", str(script)],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_common_scalar_threshold_reconstruction_contracts():
    helper = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    threshold = matching_source(LAG / "Thresholds.wl")
    full = threshold.split("(* BEGIN_NATIVE_SOFT_DRIVER *)",1)[1].split("(* END_NATIVE_SOFT_DRIVER *)",1)[0]
    threshold = threshold.replace(full,"")
    assert helper.count("T3RestoreScalarThresholdRegistry[mdl_Association") == 1
    assert helper.count("T3ScalarMassOrder[expr_,masses_List") == 1
    assert 'T3RestoreRealSingletRegistry[' not in threshold
    assert threshold.count('T3RestoreScalarThresholdRegistry[model,"phase-resolved-singlet"') == 2
    assert threshold.count('T3RestoreScalarThresholdRegistry[model,basisKind') == 1
    assert full.count('T3RestoreScalarThresholdRegistry[') == 2
    assert full.count('T3RestoreSeedCGs[') == 1
    assert threshold.count('T3RestoreSeedCGs[') == 3
    assert 'T3MissingCGNames[{tree,transitionTree}]' in threshold
    assert 'T3MissingCGNames[{transitionTree,transitionFull}]' in threshold
    assert 'T3MissingCGNames[{tree}]' in threshold
    assert 'T3MissingCGNames[{t3DTree}]' in full
    assert 'T3MissingCGNames[{t3ATree}]' in full
    assert 'MassBasis.wl' in full
    # Mixed-complex eigen-doublet code and unsupported generic split-real
    # boundary routing stay independent.
    assert 'T3ScalarBasisKind[mdl_Association]' in helper
    assert '"phase-resolved-singlet"' in helper and '"split-real"' in helper


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_scalar_threshold_shared_algebra_and_registry_stub(tmp_path):
    """Executable inert-head checks. Does not require Matchete or certify it."""
    catalog = (ROOT / "Lagrangian/model/T3ModelCatalog.wl").read_text(encoding="utf-8")
    basis = (LAG / "MassBasis.wl").read_text(encoding="utf-8")
    source = tmp_path / "scalar_reconstruction.wl"
    source.write_text(catalog + "\n" + basis + r'''
ordinary={{"A",-4},{"B",-3},{"B",1},{"C",-3},{"C",1},{"D",2},{"E",-4},{"E",2}};
split={{"A",-2},{"A",0},{"D",-2},{"D",0},{"E",-2},{"E",0}};
Do[spec=T3ScalarThresholdSpec[T3ModelFromClass@@point,"ordinary"];
 If[!AssociationQ[spec] || spec["masses"]=!={MS1,MS2},Exit[10]],{point,ordinary}];
Do[m=T3ModelFromClass@@point;spec=T3ScalarThresholdSpec[m,"split-real"];
 If[!AssociationQ[spec] || Length[spec["masses"]]=!=3 ||
  T3ScalarThresholdSpec[m,"ordinary"]=!=$Failed,Exit[11]],{point,split}];
Do[If[T3ScalarThresholdSpec[T3ModelFromClass[family,-1],"ordinary"]=!=$Failed ||
 T3ScalarThresholdSpec[T3ModelFromClass[family,-1],"split-real"]=!=$Failed,Exit[12]],{family,{"B","C"}}];
d=T3ModelFromClass["D",-2];
real=T3ScalarThresholdSpec[d,"phase-resolved-singlet"];
splitD=T3ScalarThresholdSpec[d,"split-real"];
If[real["masses"]=!={MS1,T3S2RMass,T3S2IMass} ||
 splitD["masses"]=!={MS1,T32MinusMass,T32PlusMass},Exit[13]];
If[T3ScalarThresholdSpec[T3ModelFromClass["E",-2],"phase-resolved-singlet"]=!=$Failed,Exit[14]];
(* Stub the registration API: record fields and heavy flag, leave
  existing coupling/CG data untouched. Test both explicit D schemas. *)
SetT3HeavyFields[labels_]:=True;
RemoveField[name_]:=(fieldRegistry=KeyDrop[fieldRegistry,name];Null);
DefineT3FieldObjects[mdl_,flavour_,active_]:=(Do[
 With[{f=If[label==="S1",NewScalar1,NewScalar2]},
  AssociateTo[fieldRegistry,f-><|Heavy->True|>]],{label,active}];True);
DefineField[field_,type_,opts___Rule]:=(AssociateTo[fieldRegistry,field-><|Heavy->True|>];Null);
GetFields[]:=fieldRegistry;
GetCouplings[]:=couplingRegistry;
DefineCoupling[name_,opts___Rule]:=(AssociateTo[couplingRegistry,name->True];Null);
PreserveIntegratedT3MassCouplings[active_]:=True;
ReclassifyT3Fields[mdl_,heavies_,active_]:=(fieldRegistry=<||>;DefineT3FieldObjects[mdl,False,active]);
BSMIndexType[3]:=TripletIndex;
fail=Function[{},Exit[19]];
Do[
 fieldRegistry=<|NewFermion-><|Heavy->True|>,NewScalar1-><|Heavy->False|>,NewScalar2-><|Heavy->False|>|>;
 couplingRegistry=<||>;
 spec=T3RestoreScalarThresholdRegistry[T3ModelFromClass@@point,"ordinary",fail,fail];
 If[Sort[Keys[fieldRegistry]]=!=Sort[spec["fields"]],Exit[20]],{point,ordinary}];
Do[
 fieldRegistry=<|NewFermion-><|Heavy->True|>,NewScalar1-><|Heavy->False|>,NewScalar2-><|Heavy->False|>|>;
 couplingRegistry=<||>;
 spec=T3RestoreScalarThresholdRegistry[T3ModelFromClass@@point,"split-real",fail,fail];
 If[Sort[Keys[fieldRegistry]]=!=Sort[spec["fields"]] || KeyExistsQ[couplingRegistry,T3S2Phase],Exit[21]],{point,split}];
fieldRegistry=<|NewFermion-><||>,NewScalar1-><||>,NewScalar2-><||>|>;couplingRegistry=<||>;
spec=T3RestoreScalarThresholdRegistry[d,"phase-resolved-singlet",fail,fail];
If[Sort[Keys[fieldRegistry]]=!=Sort[real["fields"]] || !KeyExistsQ[couplingRegistry,T3S2Phase],Exit[22]];
src=Matchete`Coupling[MS1,{},1]^2+Matchete`Coupling[T32PlusMass,{},1]+
 Matchete`Coupling[T32MinusMass,{},1]+Matchete`Coupling[MF,{},1]+
 Matchete`Coupling[MS1,{p},1]+Matchete`Coupling[T3S2IMass,{},1];
got=T3ScalarMassOrder[src,splitD["masses"],1,0];
expected=Matchete`Coupling[MS1,{},0]^2+Matchete`Coupling[T32PlusMass,{},0]+
 Matchete`Coupling[T32MinusMass,{},0]+Matchete`Coupling[MF,{},1]+
 Matchete`Coupling[MS1,{p},1]+Matchete`Coupling[T3S2IMass,{},1];
If[got=!=expected || T3ScalarMassOrder[got,splitD["masses"],0,1]=!=src,Exit[15]];
Matchete`PackageScope`$CGproperties[known,Indices]={dummy};
Matchete`PackageScope`$CGproperties[unknown,Indices]=Missing["Unknown"];
Matchete`PackageScope`$CGproperties[restored,Indices]=Missing["Unknown"];
DefineCG[name_,reps_,tensor_]:=(Matchete`PackageScope`$CGproperties[name,Indices]=reps);
tree=CG[known,p]+CG[Bar[unknown],q]+CG[restored,r];
If[Sort[T3MissingCGNames[{tree}]]=!=Sort[{unknown,restored}],Exit[16]];
seed=<|"CGRegistry"->{<|"Name"->"restored","RepsInputForm"->"{dummy}","TensorInputForm"->"{1}"|>}|>;
If[T3RestoreSeedCGs[{seed,seed},Function[item,Exit[17]]]=!=1 ||
  T3MissingCGNames[{tree}]=!={unknown},Exit[18]];
Print["Scalar threshold basis and mass promotion checks passed"];Exit[0];
''', encoding="utf-8")
    proc = subprocess.run(["wolframscript", "-file", str(source)],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_scalar_multiplicity_shifted_polynomial_all16():
    from collections import Counter
    from itertools import combinations_with_replacement, product
    from validation.lagrangian import UVScalarValidation as reference

    catalog = reference.parse_wolfram_manifest(reference.CLOSURE_CATALOG)
    models = [(family, alpha) for family, alphas in
              {"A":(-4,-2,0), "B":(-3,-1,1), "C":(-3,-1,1),
               "D":(-2,0,2), "E":(-4,-2,0,2)}.items() for alpha in alphas]
    total = 0
    for family, alpha in models:
        d1,d2,_ = reference.DIMS[family]
        dims = (2,2,d1,d1,d2,d2)
        hyper = (1,-1,alpha,-alpha,alpha+2,-alpha-2)
        extra = {}
        for counts in product(range(5),repeat=6):
            if (sum(counts)!=4 or not sum(counts[2:]) or sum(counts[2:])%2
                    or sum(n*y for n,y in zip(counts,hyper))
                    or counts!=reference.canonical(counts) or counts in reference.BASELINE_KEYS):
                continue
            poly = Counter({0:1})
            shift = sum(n*(d-1) for d,n in zip(dims,counts))
            for d,n in zip(dims,counts):
                powers = Counter(sum(p) for p in combinations_with_replacement(range(0,2*d,2),n))
                new = Counter()
                for p,a in poly.items():
                    for q,b in powers.items():
                        new[p+q] += a*b
                poly = new
            multiplicity = poly[shift]-poly[shift+2]
            assert multiplicity >= 0
            if multiplicity:
                extra[counts] = multiplicity
        assert extra == catalog[f"{d1}_{d2}_{alpha}"]
        total += sum(extra.values())
    assert total == 50
    potential = (ROOT / "Lagrangian/interactions/ScalarPotential.wl").read_text()
    assert 'Coefficient[poly,z,shift]-Coefficient[poly,z,shift+2]' in potential
    assert 'GeneralScalarVerifiedQuartics.wl' not in potential
    assert not any((ROOT/"Lagrangian").rglob("GeneralScalarVerifiedQuartics.wl"))
    assert not any((ROOT/"Lagrangian").rglob("GeneralScalarOperators.wl"))


@pytest.mark.skipif(shutil.which("wolframscript") is None, reason="Wolfram kernel unavailable")
def test_live_scalar_multiplicities_against_fixture():
    proc = subprocess.run(["wolframscript", "-file",
                           str(ROOT/"validation/lagrangian/CheckScalarOperatorEnumeration.wl")],
                          cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr
