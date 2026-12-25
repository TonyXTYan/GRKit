(* WRP-1 to WRP-3. The energy density of both flows from the Ricci tensor of the whole metric (the kit and SymPy go through Gauss's
   equation as well), the profiles, and the rays near the horizon as an eigenvalue problem. Every value should be True. *)
Module[{ric, rho, u, f, alc, nat, at, wall, m, s, lam},
 ric[g_, x_] := Module[{gi = Simplify[Inverse[g]], ga, n = 4},
   ga = Table[Expand[Sum[gi[[i, l]] (D[g[[l, j]], x[[k]]] + D[g[[l, k]], x[[j]]] - D[g[[j, k]], x[[l]]]), {l, n}]/2], {i, n}, {j, n}, {k, n}];
   Table[Expand[Sum[D[ga[[m, i, j]], x[[m]]] - D[ga[[m, i, m]], x[[j]]] + Sum[ga[[m, m, q]] ga[[q, i, j]] - ga[[m, j, q]] ga[[q, i, m]], {q, n}], {m, n}]], {i, n}, {j, n}]];
 (* 8 Pi rho = R_nn + R/2, n = (1, beta) *)
 rho[b_] := Module[{x = {t, X, y, z}, g, r, n = Prepend[b, 1]},
   g = Prepend[Table[Prepend[IdentityMatrix[3][[i]], -b[[i]]], {i, 3}], Prepend[-b, b . b - 1]];
   r = ric[g, x]; Expand[n . r . n + Sum[Inverse[g][[i, j]] r[[i, j]], {i, 4}, {j, 4}]/2]];
 u = X^2 + y^2 + z^2;
 at = {X -> r c, y -> r Sqrt[1 - c^2], z -> 0};
 alc = rho[{v f[u], 0, 0}]; nat = rho[v {f[u] + f'[u] (y^2 + z^2), -f'[u] X y, -f'[u] X z}];
 (* F(r) = f(r^2): F' = 2 r f', F'' = 2 f' + 4 r^2 f'' *)
 wall = q^4 (35 - 84 q + 70 q^2 - 20 q^3);
 m = {{b, 1}, {-a, -(b + k)}}; s = Sqrt[k^2 + 4 b (b + k) - 4 a]; lam = (s - k)/2;
 <|"Alcubierre's energy density" -> (Simplify[(alc /. at) + v^2/4 (2 r f'[r^2])^2 (1 - c^2)] === 0),
   "Natario's energy density" -> (Simplify[(nat /. at) + v^2/4 (3 (2 r f'[r^2])^2 c^2 + (2 r f'[r^2] + r/2 (2 f'[r^2] + 4 r^2 f''[r^2]))^2 (1 - c^2))] === 0),
   "the wall's slope" -> (Expand[D[wall, q] - 140 q^3 (1 - q)^3] === 0),
   "the wall's integral" -> (Simplify[Integrate[(i + w p)^2 (140 (p (1 - p))^3/w)^2 w, {p, 0, 1}] - 19600/w ((i^2 + i w)/12012 + w^2/45045)] === 0),
   "Alcubierre's profile" -> (FullSimplify[TrigToExp[(Tanh[g (r + R)] - Tanh[g (r - R)])/(2 Tanh[g R]) - 1/(1 + Sinh[g r]^2/Cosh[g R]^2)]] === 0),
   "the rate at which rays leave the horizon" -> (Simplify[Det[m - lam IdentityMatrix[2]]] === 0)|>]
