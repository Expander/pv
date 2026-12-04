(* Degrassi and Sirlin, Phys. Rev. D46 (1992) 3104 *)
(* Arguments are interpreted as squared. *)

B0[p_, m1_, m2_, q_] := B0[p, m2, m1, q] /; m1 > m2

B0[p_, m1_, m2_, q_] :=
    Delta + Log[q/m2] /; PossibleZeroQ[p] && PossibleZeroQ[m1 - m2]

B0[p_, m1_, m2_, q_] :=
    Delta + 1 + (m1 Log[q/m1] - m2 Log[q/m2])/(m1 - m2) /; PossibleZeroQ[p]

B0[p_, m1_, m2_, q_] :=
    Module[{a = m1 / p, b = m2 / p, delta},
           delta = a - b;
           (* Log[q/m] is on the correct branch for m - I eps with m < 0 *)
           (Delta + 2
            + (1 + delta)/2 Log[q / m1]
            + (1 - delta)/2 Log[q / m2]
            - 2 Omega[a, b]
            + I Pi Sign[p] Cut[a, b])
    ];

Omega[a_, b_] :=
    Omega[a, b, (a + b)/2 - (a - b)(a - b)/4 - 1/4];

Omega[a_, b_, C_] :=
    Module[{sC = Sqrt[C]},
           sC (ArcTan[(1 + a - b) / (2 sC)] + ArcTan[(1 - a + b) / (2 sC)])
    ] /; C > 0;

(* real part, see Cut[a, b] for the imaginary part *)
Omega[a_, b_, C_] :=
    Module[{sC = Sqrt[-C]},
           sC / 2 Log[Abs[((a + b - 1)/2 - sC) / ((a + b - 1)/2 + sC)]]
    ] /; C < 0;

Omega[a_, b_, C_] := 0 /; PossibleZeroQ[C];

(* Contribution to Im[B0]/Pi from the branch cut of Omega[a, b] for
   C < 0, where 2 Sqrt[-C] is the distance between the two real zeros of
   z a + (1 - z) b - z (1 - z). *)
Cut[a_, b_] :=
    Module[{sC = Sqrt[(a - b)(a - b)/4 + 1/4 - (a + b)/2]},
           Which[a b < 0, sC,                              (* one zero in (0,1) *)
                 a > 0 && b > 0 && Sqrt[a] + Sqrt[b] < 1, 2 sC, (* above threshold *)
                 True, 0]
    ];
