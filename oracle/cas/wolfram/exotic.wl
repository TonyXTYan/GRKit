(* EXO-1 to EXO-3 by other routes: the path from the full four-dimensional geodesic equation instead of a Hamiltonian on the
   equator, the root-free sweep from random quartics in exact numbers, the dust's shift from its tensor form, and the
   falling ball's u by integration. Every value should be True. *)
Module[{A, g, gi, x, G, path, sweep, shift, ball},
 A[r_] := 1 - 2/r + q^2/r^2;
 x = {t, r, th, ph};
 g = DiagonalMatrix[{-A[r], 1/A[r], r^2, r^2 Sin[th]^2}]; gi = Inverse[g];
 G = Table[Sum[gi[[a, e]] (D[g[[e, b]], x[[c]]] + D[g[[e, c]], x[[b]]] - D[g[[b, c]], x[[e]]]), {e, 4}]/2, {a, 4}, {b, 4}, {c, 4}];
 (* r'' of light on the equator, with t' = 1/A, ph' = b/r^2, r'^2 = 1 - A b^2/r^2, against the derivative of the first integral *)
 path = With[{k = {1/A[r], rd, 0, b/r^2}},
   Simplify[(-Sum[G[[2, i, j]] k[[i]] k[[j]], {i, 4}, {j, 4}] /. th -> Pi/2 /. rd^2 -> 1 - A[r] b^2/r^2) - D[1 - A[r] b^2/r^2, r]/2] === 0];
 sweep = And @@ Table[SeedRandom[s]; Module[{c = Append[RandomInteger[{-9, 9}, 4]/40, 1], p, f, w, g2, g3, e, u = 1/7, v = 3/5, n},
     p[z_] := c[[1]] z^4 + 4 c[[2]] z^3 + 6 c[[3]] z^2 + 4 c[[4]] z + c[[5]];
     If[NMinimize[{p[z], u <= z <= v}, z][[1]] <= 0, True,
      f = c[[1]] u^2 v^2 + 2 c[[2]] u v (u + v) + c[[3]] (u^2 + 4 u v + v^2) + 2 c[[4]] (u + v) + c[[5]];
      w = (f + Sqrt[p[u] p[v]])/(2 (u - v)^2);
      g2 = c[[1]] c[[5]] - 4 c[[2]] c[[4]] + 3 c[[3]]^2;
      g3 = c[[1]] c[[3]] c[[5]] + 2 c[[2]] c[[3]] c[[4]] - c[[3]]^3 - c[[1]] c[[4]]^2 - c[[2]]^2 c[[5]];
      e = z /. NSolve[4 z^3 - g2 z - g3 == 0, z, WorkingPrecision -> 40];
      n = NIntegrate[1/Sqrt[p[z]], {z, u, v}, WorkingPrecision -> 40, PrecisionGoal -> 25];
      Abs[Re[CarlsonRF @@ (w - e)] - n] < 10^-24]], {s, 12}];
 (* -k.u for dust with energy 1 and light with energy 1, both outward, against the rationalised form, on both sides of r = 2 *)
 shift = And @@ Flatten[Table[With[{a = 1 - 2/r0, ru = Sqrt[2/r0]}, With[{rk = Sqrt[1 - a b0^2/r0^2]},
      Simplify[(1/a - ru rk/a) - (1 + ru^2 b0^2/r0^2)/(1 + ru rk)] === 0]], {r0, {1/10, 1, 3, 10}}, {b0, {0, 1, 5}}]];
 ball = And @@ Table[With[{u = Function[h, -4 (Log[Sqrt[R/2 - 1] Cos[h/2] - Sin[h/2]] + R Cos[h/2]^2/4 - Sqrt[R/2 - 1]/2 (h + R/4 (h + Sin[h])))],
      E0 = Sqrt[1 - 2/R], T = Sqrt[R^3/8]},
     Abs[u[1/2] - u[-5/2] - NIntegrate[T (1 + Cos[h])/(E0 - Sin[h] R/2/(T (1 + Cos[h]))), {h, -5/2, 0, 1/2}, WorkingPrecision -> 40, PrecisionGoal -> 25]] < 10^-22],
   {R, {3, 10}}];
 <|"path" -> path, "sweep without roots" -> sweep, "shift of the dust" -> shift, "the ball's u" -> ball|>]
