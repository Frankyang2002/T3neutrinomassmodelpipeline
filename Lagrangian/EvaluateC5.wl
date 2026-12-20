(* Evaluate an exported Matchete C5 without loading Matchete.
   selected: evaluate the requested y2/y2Conj channel for each point.
   all: decompose the expression into every quadratic Yukawa monomial.
   Mode comes from evaluation_mode in the points JSON (or the point schema).

   In this numerical context Coupling[...] and Bar[...] are inert syntax;
   loading Matchete can introduce premature evaluation and FE messages.
   CLI: coefficient.txt parameter_points.json result.json *)
ClearAll["Global`*"];
args = Rest[$ScriptCommandLine];
If[Length[args] =!= 3, Print["Usage: coefficient.txt points.json result.json"]; Exit[2]];
raw = Import[args[[1]], "Text"];
(* Do NOT Needs["Matchete`"] here: the coefficient is already matched.
   Explicitly inert symbolic heads are enough for the numerical replacement. *)
expr = Quiet @ Check[ToExpression[raw, InputForm], $Failed];
If[expr === $Failed, Print["ERROR: cannot parse input C5"]; Exit[3]];
payload = Import[args[[2]], "RawJSON"];
If[!AssociationQ[payload] || !ListQ[Lookup[payload,"points",None]],
 Print["ERROR: malformed parameter points"]; Exit[3]];
complexValue[x_] := If[AssociationQ[x], N[x["real"] + I x["imag"]], N[x]];
points = payload["points"];
evaluationMode = Lookup[payload, "evaluation_mode",
  If[AllTrue[points, AssociationQ[#] && KeyExistsQ[#, "channel"] &],
    "selected", "all"]];
If[!MemberQ[{"selected", "all"}, evaluationMode],
  Print["ERROR: evaluation_mode must be selected or all"]; Exit[3]];
If[!AllTrue[points, AssociationQ],
  Print["ERROR: malformed parameter point"]; Exit[3]];
If[evaluationMode === "selected" &&
    !AllTrue[points, KeyExistsQ[#, "channel"] &],
  Print["ERROR: selected mode needs a channel in each point"]; Exit[3]];

EvaluateSelectedC5[] := (
(* Never use N[...] with Check[...] as a success gate: some harmless
   numerical precision messages make Check return $Failed. *)
results = Table[
  Module[{params, channel, resolve, evaluated, numeric, valid, badCouplings,
          badSymbols, otherHeads, index},
    params = AssociationMap[complexValue, point["couplings"]];
    channel = point["channel"]; index = point["index"];
    resolve[s_Symbol] := Module[{key = SymbolName[s]},
      Which[
        key === "y1", 1,
        key === "y2", If[channel === "y2", 1, 0],
        key === "y2Conj", If[channel === "y2Conj", 1, 0],
        KeyExistsQ[params, key], params[key],
        True, Missing["UnmappedCoupling", key]
      ]
    ];
    evaluated = expr /. {
      HoldPattern[Bar[Coupling[s_Symbol, ___]]] :> Conjugate[resolve[s]],
      HoldPattern[Coupling[s_Symbol, ___]] :> resolve[s]
    };
    evaluated = evaluated /. (s_Symbol /; SymbolName[s] === "hbar") :>
      payload["hbar_value"];
    badCouplings = DeleteDuplicates @ Cases[evaluated, _Coupling, Infinity];
    badSymbols = DeleteDuplicates @ Cases[evaluated,
      s_Symbol /; Context[s] =!= "System`" &&
        !MemberQ[{True,False}, s] :> ToString[s, InputForm], Infinity];
    If[badCouplings =!= {} || Cases[evaluated, _Missing, Infinity] =!= {},
      Print["ERROR: unresolved parameter in ", channel, " / ", index,
        "; couplings=", InputForm[badCouplings],
        "; missing=", InputForm[Cases[evaluated,_Missing,Infinity]]];
      <|"ok"->False,"channel"->channel,"index"->index|>,
      numeric = Quiet[N[evaluated, MachinePrecision]];
      (* A pre-encoded complex number may arrive as a RawJSON association.
         Decode it BEFORE NumberQ, rather than rejecting valid numerical
         values simply because their head is Association. *)
      If[AssociationQ[numeric] &&
          KeyExistsQ[numeric, "real"] && KeyExistsQ[numeric, "imag"],
        numeric = complexValue[numeric];
      ];
      valid = NumberQ[numeric] && FreeQ[numeric, Indeterminate|ComplexInfinity|DirectedInfinity[___]] &&
        TrueQ[Abs[Re[numeric]] < Infinity] && TrueQ[Abs[Im[numeric]] < Infinity];
      If[!TrueQ[valid],
        Print["ERROR: nonnumeric kernel in ",channel," / ",index,
          "; head=",Head[numeric],
          "; expression preview=",ToString[Short[numeric, 3],InputForm],
          "; symbols=",InputForm[badSymbols]];
        <|"ok"->False,"channel"->channel,"index"->index|>,
        <|"ok"->True,"channel"->channel,"index"->index,
          "real"->N[Re[numeric]],"imag"->N[Im[numeric]]|>
      ]
    ]
  ], {point, payload["points"]}
];
Export[args[[3]], <|"results"->results|>, "RawJSON"];
If[!AllTrue[results, TrueQ[Lookup[#,"ok",False]]&], Exit[4]];
Print["Evaluated ",Length[results]," Matchete C5 kernels."];
);

EvaluateAllC5Channels[] := (
yukawaNames = {"y1", "y2", "y1Conj", "y2Conj"};
(* Use unique dummy symbols for bare and conjugated Yukawa factors. *)
marker[n_String, bar_] := Symbol["Global`T3YUK" <> n <> If[bar, "Bar", "Plain"]];
withY = expr /. {
  HoldPattern[Bar[Coupling[s_Symbol, ___]]] /; MemberQ[yukawaNames, SymbolName[s]] :>
    marker[SymbolName[s], True],
  HoldPattern[Coupling[s_Symbol, ___]] /; MemberQ[yukawaNames, SymbolName[s]] :>
    marker[SymbolName[s], False]
};
vars = DeleteDuplicates @ Cases[withY, x_Symbol /; StringStartsQ[SymbolName[x], "T3YUK"], Infinity];
vars = SortBy[vars, SymbolName];
Print["Yukawa markers: ", InputForm[vars]];
If[Length[vars] < 2, Print["ERROR: fewer than two Yukawa markers"]; Exit[4]];
(* CoefficientRules ensures every Yukawa monomial is kept separately;
   rejecting other degrees prevents silently discarding contributions. *)
rules = CoefficientRules[withY, vars];
If[AnyTrue[rules, Total[First[#]] != 2 &],
 Print["ERROR: C5 contains Yukawa-degree other than two: ",
   InputForm[DeleteDuplicates[Total[First[#]] & /@ rules]]]; Exit[5]
];
channels = Select[rules, Total[First[#]] == 2 &];
If[channels === {}, Print["ERROR: no quadratic Yukawa channels"]; Exit[5]];
channelName[exps_List] := StringRiffle[Flatten[Table[
  ConstantArray[SymbolName[vars[[i]]], exps[[i]]], {i, Length[vars]}]], "__"];
results = Flatten[Table[
  Module[{pt = point, index, p, val, remaining, invalid, exp, ch},
    index = pt["index"];
    p = Association @ KeyValueMap[(#1 -> complexValue[#2]) &, pt["couplings"]];
    Table[
      exp = First[rule]; ch = channelName[exp];
      val = Last[rule] /. {
        HoldPattern[Bar[Coupling[s_Symbol, ___]]] :>
          If[KeyExistsQ[p, SymbolName[s]], Conjugate[p[SymbolName[s]]],
             Missing["Unmapped", SymbolName[s]]],
        HoldPattern[Coupling[s_Symbol, ___]] :>
          If[KeyExistsQ[p, SymbolName[s]], p[SymbolName[s]],
             Missing["Unmapped", SymbolName[s]]]
      };
      (* Materialize the JSON scalar before constructing the replacement rule.
         The old RuleDelayed retained payload[hbar_value] as unevaluated code. *)
      With[{loopFactorValue = N[Lookup[payload, "hbar_value", 1.0]]},
        val = val /. (s_Symbol /; SymbolName[s] === "hbar") :> loopFactorValue
      ];
      (* Coefficient data and coupling values must be scalar, not JSON associations. *)
      If[AssociationQ[val] && KeyExistsQ[val, "real"] && KeyExistsQ[val, "imag"],
        val = complexValue[val]
      ];
      remaining = DeleteDuplicates @ Cases[val, _Missing | _Coupling, Infinity];
      invalid = remaining =!= {};
      If[!invalid, val = Quiet[N[val, MachinePrecision]];
        invalid = !NumberQ[val] || !FreeQ[val, Indeterminate | ComplexInfinity | DirectedInfinity[___]]];
      If[invalid,
        Print["ERROR index=", index, " channel=", ch, " remaining=", InputForm[remaining],
           " preview=", InputForm[Short[val, 2]]];
        <|"ok"->False,"index"->index,"channel"->ch|>,
        <|"ok"->True,"index"->index,"channel"->ch,
          "factors"->Flatten[Table[ConstantArray[SymbolName[vars[[i]]], exp[[i]]],
                         {i,Length[vars]}]],
          "real"->N[Re[val]],"imag"->N[Im[val]]|>
      ], {rule, channels}]
  ], {point, payload["points"]}], 1];
Export[args[[3]], <|"results"->results, "channels"->(channelName[First[#]]& /@ channels)|>, "RawJSON"];
If[!AllTrue[results, TrueQ[Lookup[#, "ok", False]] &], Exit[6]];
Print["Evaluated ", Length[results], " numerical C5 kernels."];
);

If[evaluationMode === "selected", EvaluateSelectedC5[], EvaluateAllC5Channels[]];
Exit[0];
