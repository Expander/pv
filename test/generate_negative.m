(*
  Generates test/data/B0_negative.txt: B0 with at least one negative
  squared argument, including limiting cases.

  Usage (from the repository root directory):

     wolframscript -file test/generate_negative.m

  Columns: p^2, m1^2, m2^2, q^2, Re[B0], Im[B0]
*)

Get["math/B0_PBMZ.m"];

Delta = 0;
$MaxExtraPrecision = 2000;

(* exact value of the double closest to x *)
ToDouble[x_] := SetPrecision[N[x], Infinity];

(* B0 for m^2 - I*0 *)
B0Ref[p_, m1_, m2_, q_] := 1 + Log[q/(m1 + m2)] /; p == 0 && m1 m2 == 0

(* For p < 0 the term Log[p/q] in B0_PBMZ.m is evaluated on the wrong
   side of the branch cut, which shifts Im[B0] by -2 Pi. *)
B0Ref[p_, m1_, m2_, q_] :=
    RemoveEps[B0[p, m1, m2, q]] + If[p < 0, 2 Pi I, 0]

(* For a vanishing mass the result may contain the unsimplified
   combination Log[I a eps] - Log[-I a eps], which is independent of
   eps > 0. *)
RemoveEps[expr_] :=
    expr /. s_Symbol /; StringStartsQ[SymbolName[Unevaluated[s]], "eps"] :> 1

(* decimal representation with n significant digits *)
Format17[x_, n_:17] :=
    Module[{e, i, str},
           If[Abs[x] < 10^-40, Return["0"]];
           e = Floor[Log10[Abs[x]]];
           i = Round[Abs[x] 10^(n - 1 - e)];
           If[i >= 10^n, e++; i = Round[Abs[x] 10^(n - 1 - e)]];
           str = IntegerString[i, 10, n];
           str = Which[-5 <= e < 0, "0." <> StringRepeat["0", -e - 1] <> str,
                       0 <= e < n - 1, StringInsert[str, ".", e + 2],
                       True, StringInsert[str, ".", 2] <> "e" <> ToString[e]];
           If[x < 0, "-", ""] <> str
    ];

(* arguments are short decimal numbers: strip trailing zeros *)
FormatArg[x_] :=
    StringReplace[Format17[x], {RegularExpression["\\.0+(?=e|$)"] -> "",
                                RegularExpression["(\\.\\d*?[1-9])0+(?=e|$)"] -> "$1"}];

Row17[args_] :=
    Module[{val = N[B0Ref @@ (ToDouble /@ args), {Infinity, 60}]},
           If[!NumericQ[val], Return[$Failed]];
           StringRiffle[Join[FormatArg /@ args, Format17 /@ {Re[val], Im[val]}], "\t"]
    ];

signs = Rest[Tuples[{1, -1}, 3]]; (* all except (+,+,+) *)

(* apply all sign combinations to {p, m1, m2} *)
Signed[pts_] := Flatten[Table[Append[Take[pt, 3] s, pt[[4]]], {pt, pts}, {s, signs}], 1];

basic = {{1,1,2,1}, {1,2,1,1}};

grid = Append[#, 1]& /@ Tuples[{-3, -1, -1/2, 0, 1/2, 1, 3}, 3];

scales = {{1,2,3,5/2}, {1,2,3,10^4}, {1,2,3,10^-4}};

limits = Join @@ Table[
    {
        {d, 1, 2, 1},         (* p -> 0 *)
        {d, 2, 2, 1},         (* p -> 0, equal masses *)
        {d, 0, 2, 1},         (* p -> 0, one massless *)
        {1/d, 1, 2, 1},       (* p -> Infinity *)
        {1, d, 3, 1},         (* m1 -> 0, |p| < |m2| *)
        {3, d, 1, 1},         (* m1 -> 0, |p| > |m2| *)
        {2, d, 2, 1},         (* m1 -> 0, |p| == |m2| *)
        {1, d, d, 1},         (* m1, m2 -> 0 *)
        {1, d, 2 d, 1},       (* m1, m2 -> 0 *)
        {d, d, 2, 1},         (* p, m1 -> 0 *)
        {d, d, d, 1},         (* p, m1, m2 -> 0 *)
        {0, d, 2, 1},         (* p == 0, m1 -> 0 *)
        {0, 2, 2 (1 + d), 1}, (* p == 0, m1 -> m2 *)
        {1, 2, 2 (1 + d), 1}, (* m1 -> m2 *)
        {2 (1 + d), 0, 2, 1}, (* p -> m2, m1 == 0 *)
        {2 (1 - d), 0, 2, 1}, (* p -> m2, m1 == 0 *)
        {9 (1 + d), 1, 4, 1}, (* threshold, p -> (sqrt(m1) + sqrt(m2))^2 *)
        {9 (1 - d), 1, 4, 1},
        {1 + d, 1, 4, 1},     (* pseudo-threshold, p -> (sqrt(m1) - sqrt(m2))^2 *)
        {1 - d, 1, 4, 1}
    },
    {d, {10^-5, 10^-10, 10^-15}}];

thresholds = {{4,1,1,1}, {9,1,4,1}, {1,1,4,1}, {2,0,2,1}, {1,2,1,1}};

points = DeleteDuplicates @ Join[
    Signed[basic], grid, Signed[scales], Signed[thresholds], Signed[limits]];

(* at least one negative argument *)
points = Select[points, Min[Take[#, 3]] < 0 &];

Print["Calculating ", Length[points], " points"];

DistributeDefinitions[B0, B0Ref, RemoveEps, ToDouble, Format17, FormatArg, Row17, Delta];
ParallelEvaluate[$MaxExtraPrecision = 2000];
rows = ParallelMap[Row17, points, Method -> "FinestGrained"];

If[!AllTrue[rows, StringQ],
   Print["Error: non-numeric result for ", Pick[points, StringQ /@ rows, False]];
   Exit[1]];

Export["test/data/B0_negative.txt", StringRiffle[rows, "\n"] <> "\n", "Text"];
