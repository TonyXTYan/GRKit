(* LEN-7. Page and Thorne's flux from the conservation laws, with circular orbits taken from Kerr's metric, x = Sqrt[r].
   Every value should be True. *)
Module[{gtt, gtp, gpp, Om, d, ut2, e, l, lp, q, isco, kn, f, x0, br},
 d[u_] := D[u, x]/(2 x);
 gtt = -(1 - 2/x^2); gtp = -2 a/x^2; gpp = x^4 + a^2 + 2 a^2/x^2; Om = 1/(x^3 + a);
 q = x^3 - 3 x + 2 a; isco = x^4 - 6 x^2 + 8 a x - 3 a^2;
 ut2 = -1/Together[gtt + 2 gtp Om + gpp Om^2]; e = -(gtt + gtp Om); l = gtp + gpp Om; lp = d[l] + l d[ut2]/(2 ut2);
 (* the closed form's bracket at a = 9/10, by its roots, against the integral *)
 x0 = x /. FindRoot[(isco /. a -> 9/10) == 0, {x, 3/2}, WorkingPrecision -> 40];
 kn = x /. NSolve[(q /. a -> 9/10) == 0, x, WorkingPrecision -> 40];
 br[X_] := X - x0 - 27/20 Log[X/x0] - Total[3 (# - 9/10)^2/(# (3 #^2 - 3)) Log[(X - #)/(x0 - #)] & /@ kn];
 f[X_] := NIntegrate[Evaluate[(isco/(x q)) /. a -> 9/10], {x, x0, X}, WorkingPrecision -> 30];
 <|"geodesic" -> (Together[d[gtt] + 2 Om d[gtp] + Om^2 d[gpp]] === 0),
   "E - Omega L = 1/u^t" -> (Together[(e - Om l) ut2 - 1] === 0),
   "the integrand" -> (Together[(e - Om l) lp ut2 2 x - isco/(x q)] === 0),
   "the prefactor" -> (Together[-d[Om] ut2/(4 Pi x^2) - 3/(8 Pi x^4 q)] === 0),
   "the closed form" -> (Abs[br[3] - f[3]] < 10^-20 && Abs[br[10] - f[10]] < 10^-20)|>]
