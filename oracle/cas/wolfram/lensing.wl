(* LEN-1. The third-order bends, from exact 60-digit integrals instead of a series: at b = 10^6 ... the remainder after the
   first three orders must fall as b^-4. Every value should be True. *)
Module[{bend, ser, ok},
 bend[a_, q_, b_] := Module[{r0, c, g},
   (* equatorial light, M = 1: R = (r^2 + a^2 - a b)^2 - D (b - a)^2, D = r^2 - 2 r + a^2 + q^2 *)
   r0 = Max[Select[r /. NSolve[r^4 + (a^2 - b^2) r^2 + 2 (b - a)^2 r - q^2 (b - a)^2 == 0, r, WorkingPrecision -> 90], Im[#] == 0 &]];
   c = CoefficientList[PolynomialQuotient[r^4 + (a^2 - b^2) r^2 + 2 (b - a)^2 r - q^2 (b - a)^2, r - r0, r], r];
   g[s_] := With[{r = r0 + s^2}, 2 ((b - a) + a (r^2 + a^2 - a b)/(r^2 - 2 r + a^2 + q^2))/Sqrt[c.r^Range[0, 3]]];
   (* s = Sqrt[r0] tan x *)
   Abs[2 NIntegrate[g[Sqrt[r0] Tan[x]] Sqrt[r0] Sec[x]^2, {x, 0, Pi/4, Pi/2}, WorkingPrecision -> 60, PrecisionGoal -> 40, MaxRecursion -> 20]] - Pi];
 ser[a_, q_, b_] := 4/b + (15 Pi/4 - 4 a - 3 Pi q^2/4)/b^2 + (128/3 - 10 Pi a + 4 a^2 - 16 q^2)/b^3;
 ok[a_, q_] := With[{d = Table[(bend[a, q, b] - ser[a, q, Abs[b]]) b^4, {b, {10^5, 10^6}}]}, Abs[d[[1]]/d[[2]] - 1] < 10^-3 && Abs[d[[2]]] < 2000];
 <|"Schwarzschild" -> ok[0, 0], "Kerr, a = 9/10" -> ok[9/10, 0], "charged, Q = 4/5" -> ok[0, 4/5],
   "the patch" -> (Normal[Series[2/Sqrt[1 - 4 e^2] (Pi/2 + ArcSin[2 e]) - Pi - (4 e + 2 Pi e^2 + 32/3 e^3), {e, 0, 3}]] === 0)|>]
