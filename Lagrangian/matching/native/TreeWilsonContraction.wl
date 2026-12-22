(* Common exact tree-level indexed-F flavour contraction. No hard-loop
   counterterms or running are introduced. extraSpecies is 0 (none),
   1 (y1Conj) or 2 (y2Conj). Preserve every non-Yukawa factor. *)
ClearAll[T3IndexedFMass,T3IndexedYukawa,T3ContractTreeWilson];
T3IndexedFMass[x_] := Replace[Unevaluated[x],{
  HoldPattern[Power[Coupling[MF,{r:Index[_,NFlavor]},0],-1]] :> r,
  _ :> Missing["NoMF"]}];
T3IndexedYukawa[x_] := Replace[Unevaluated[x],{
  HoldPattern[Coupling[n:(y1|y2|y1Conj|y2Conj),
      {p:Index[_,Flavor],r:Index[_,NFlavor]},0]] :>
    <|"name"->n,"p"->p,"r"->r,"barred"->False|>,
  HoldPattern[Bar[Coupling[n:(y1|y2|y1Conj|y2Conj),
      {p:Index[_,Flavor],r:Index[_,NFlavor]},0]]] :>
    <|"name"->n,"p"->p,"r"->r,"barred"->True|>,
  _ :> Missing["NotYukawa"]}];
T3ContractTreeWilson[expr_,extraSpecies_Integer,fail_] := Module[
  {leftNames,rightNames,counts=<|"baseline"->0,"extra"->0|>,convert,terms,result},
  If[!MemberQ[{0,1,2},extraSpecies],fail["Unsupported extra-Yukawa orientation"];Return[$Failed]];
  leftNames=If[extraSpecies===1,{y1,y1Conj},{y1}];
  rightNames=If[extraSpecies===2,{y2,y2Conj},{y2}];
  convert[term_] := Module[{factors,masses,positions,r,parsed,leftPos,rightPos,
      left,right,kind,w,remainder},
    factors=If[Head[term]===Times,List@@term,{term}];
    masses=T3IndexedFMass /@ factors;
    positions=Select[Range[Length[masses]],!MissingQ[masses[[#]]] &];
    If[positions==={},Return[term]];
    If[Length[positions]=!=1,fail["Ambiguous indexed inverse F mass"];Return[$Failed]];
    r=masses[[First[positions]]];parsed=T3IndexedYukawa /@ factors;
    leftPos=Select[Range[Length[parsed]],AssociationQ[parsed[[#]]] &&
      MemberQ[leftNames,parsed[[#]]["name"]] && parsed[[#]]["r"]===r &];
    rightPos=Select[Range[Length[parsed]],AssociationQ[parsed[[#]]] &&
      MemberQ[rightNames,parsed[[#]]["name"]] && parsed[[#]]["r"]===r &];
    If[Length[leftPos]=!=1 || Length[rightPos]=!=1,
      fail["No unique allowed y1/y2/MF flavour contraction"];Return[$Failed]];
    left=parsed[[First[leftPos]]];right=parsed[[First[rightPos]]];
    If[left["barred"] =!= right["barred"],
      fail["Mixed barred/unbarred Yukawa sectors"];Return[$Failed]];
    kind=If[left["name"]===y1 && right["name"]===y2,"baseline","extra"];
    w=Coupling[If[kind==="baseline",T3EFT1W12,T3EFT1WExtra],
       {left["p"],right["p"]},0];
    If[TrueQ[left["barred"]],w=Bar[w]];
    remainder=Delete[factors,List /@ Sort[{First[positions],First[leftPos],First[rightPos]}]];
    counts[kind]++;
    Times@@Append[remainder,w]
  ];
  terms=If[Head[expr]===Plus,List@@expr,{expr}];
  result=convert /@ terms;
  If[MemberQ[result,$Failed],Return[$Failed]];
  <|"expression"->Plus@@result,"counts"->counts|>
];
