(* ELL-7, ELL-8, KER-10 and LEN-10. Jacobi functions and complete integrals from arithmetic-geometric means, a radius from its
   Mino time, and an image that winds round the photon sphere. Every value should be True. *)
Module[{near, means, jac, sn, e, rad, ode, p, sw, x},
 near[u_, v_, tol_] := Abs[u - v] <= tol Abs[v];
 (* {a, b} from {1, Sqrt[1 - m]} down, as the kit keeps them, and the way back up *)
 means[m_] := NestList[{Mean[#], Sqrt[Times @@ #]} &, {1, Sqrt[1 - m]}, 8];
 jac[u_, m_] := Module[{l = means[m], M, x0, t0, d0 = 1}, M = Last[l][[1]]; x0 = Cot[M u]; t0 = M x0;
   Do[x0 = x0 t0; t0 = t0 d0; d0 = (ab[[2]] + x0)/(ab[[1]] + x0); x0 = t0/ab[[1]], {ab, Reverse[Most[l]]}]; {1/Sqrt[1 + t0^2], t0/Sqrt[1 + t0^2]}];
 (* E = K (1 - Sum 2^(n-1) c_n^2) *)
 e[m_] := With[{l = means[m]}, Pi/(2 Last[l][[1]]) (1 - m/2 - Sum[2^(n - 1) (Subtract @@ l[[n]]/2)^2, {n, 1, 8}])];
 (* the radius for a quartic with roots -b +- i a1, b +- i a2, a2 >= a1: r(tau) solves (dr/dtau)^2 = R(r), and is infinite at 0 *)
 rad[b_, a1_, a2_][tau_] := Module[{c1 = Sqrt[(a1 - a2)^2 + 4 b^2], c2 = Sqrt[(a1 + a2)^2 + 4 b^2], g0, m, z},
   m = 4 c1 c2/(c1 + c2)^2; g0 = -Sqrt[(4 a2^2 - (c1 - c2)^2)/((c1 + c2)^2 - 4 a2^2)];
   z = EllipticF[Pi/2 + ArcTan[g0], m] - (c1 + c2)/2 tau;
   b + a2 (JacobiSN[z, m] - g0 JacobiCN[z, m])/(JacobiCN[z, m] + g0 JacobiSN[z, m])];
 ode[b_, a1_, a2_, tau_] := With[{r0 = N[rad[b, a1, a2][tau], 40]},
   near[NIntegrate[1/Sqrt[((r + b)^2 + a1^2) ((r - b)^2 + a2^2)], {r, r0, 2 r0, 10 r0, Infinity}, WorkingPrecision -> 30, PrecisionGoal -> 18], tau, 10^-16]];
 (* order 4 from r = 6 to 30 a radian apart: the kit's test holds b/b_c - 1 = 6.302899330057309*10^-6 *)
 sw[ex_] := Module[{b = 3 Sqrt[3] (1 + ex), us}, us = Sort[Re[u /. NSolve[1/b^2 - u^2 + 2 u^3 == 0, u, WorkingPrecision -> 60]]];
   Total[Table[NIntegrate[2/Sqrt[2 (us[[2]] - w^2 - us[[1]]) (us[[3]] - us[[2]] + w^2)], {w, 0, 10^-3, 10^-2, 10^-1, Sqrt[us[[2]] - 1/rr]},
      WorkingPrecision -> 30, PrecisionGoal -> 16], {rr, {6, 30}}]]];
 <|"sn and cn from the means" -> (And @@ Flatten[Table[With[{j = jac[N[u, 50], N[m, 50]]}, {near[j[[1]], JacobiSN[N[u, 50], m], 10^-38], near[j[[2]], JacobiCN[N[u, 50], m], 10^-38]}],
      {u, {1/5, 1, 3/2}}, {m, {1/100, 1/2, 9/10}}]]),
   "K is the mean" -> (And @@ Table[near[Pi/(2 ArithmeticGeometricMean[1, N[Sqrt[1 - m], 50]]), EllipticK[N[m, 50]], 10^-40], {m, {10^-9, 1/2, 1 - 10^-9}}]),
   "E is the sum" -> (And @@ Table[near[e[N[m, 60]], EllipticE[N[m, 60]], 10^-40], {m, {10^-9, 1/2, 1 - 10^-9}}]),
   "a radius with no real root" -> (And @@ (ode @@@ {{1, 1/2, 2, 1/10}, {3/2, 1, 3/2, 1/4}, {1/3, 1/4, 1, 1/2}})),
   "order 4 round the photon sphere" -> near[sw[SetPrecision[6.302899330057309*^-6, 40]], 4 Pi + 1, 4*10^-15]|>]
