(* BRI-1, BRI-4 and BRI-5. Kruskal's chart is Ricci-flat, with r(U V) known only by its slope; the matter of a throat from the
   Ricci tensor (SymPy goes through the Riemann tensor's frame components); its integrals. Every value should be True. *)
Module[{ric, dr, F, kr, mt, sc, G, k, y, Rc, val},
 ric[g_, x_, d_] := Module[{gi = Inverse[g], ga, n = 4},
   ga = Table[Together[Sum[gi[[i, h]] (d[g[[h, j]], x[[k]]] + d[g[[h, k]], x[[j]]] - d[g[[j, k]], x[[h]]]), {h, n}]/2], {i, n}, {j, n}, {k, n}];
   Table[Together[Sum[d[ga[[h, i, j]], x[[h]]] - d[ga[[h, i, h]], x[[j]]] + Sum[ga[[h, h, q]] ga[[q, i, j]] - ga[[h, j, q]] ga[[q, i, h]], {q, n}], {h, n}]], {i, n}, {j, n}]];
 (* 2M = 1, z = cos(theta), e = Exp[-r]; -U V = (r - 1) Exp[r] gives dr/dU = -V e/r, dr/dV = -U e/r *)
 dr[f_, x_] := D[f, x] + If[x === U, -V, If[x === V, -U, 0]] e/r (D[f, r] - e D[f, e]);
 F = 4 e/r;
 kr = Together[ric[{{0, -F/2, 0, 0}, {-F/2, 0, 0, 0}, {0, 0, r^2/(1 - z^2), 0}, {0, 0, 0, r^2 (1 - z^2)}}, {U, V, z, p}, dr] /. V -> (1 - r)/(e U)];
 mt = ric[DiagonalMatrix[{-A[s]^2, 1, R[s]^2/(1 - z^2), R[s]^2 (1 - z^2)}], {t, s, z, p}, D];   (* A = Exp[Phi] *)
 val = {mt[[1, 1]]/A[s]^2, mt[[2, 2]], mt[[3, 3]] (1 - z^2)/R[s]^2};
 sc = -val[[1]] + val[[2]] + 2 val[[3]]; G = val + {1, -1, -1} sc/2;
 k = (1 - R'[s]^2)/R[s]^2; y = s/a; Rc = b + a/16 y^2 (15 - 5 y^2 + y^4);
 <|"Kruskal's chart is Ricci-flat" -> (Union[Flatten[kr]] === {0}),
   "8 Pi rho" -> (Together[G[[1]] - (k - 2 R''[s]/R[s])] === 0),
   "8 Pi p_l" -> (Together[G[[2]] - (2 A'[s] R'[s]/(A[s] R[s]) - k)] === 0),
   "8 Pi p_t" -> (Together[G[[3]] - (A''[s]/A[s] + (A'[s]/A[s] R'[s] + R''[s])/R[s])] === 0),
   "energy of the compact throat" -> (Expand[Integrate[Expand[(1 - D[Rc, s]^2 - 2 Rc D[Rc, s, s])/2], {s, -a, a}] + 2 b - 355 a/1848] === 0),
   "null-energy integral of Ellis" -> (Integrate[-2 a^2/(s^2 + a^2)^2, {s, -Infinity, Infinity}, Assumptions -> a > 0] === -Pi/a),
   "light through Ellis" -> (Abs[NIntegrate[7/10/Sqrt[1 - 49/100 Cos[w]^2], {w, -Pi/2, Pi/2}, WorkingPrecision -> 30] - 14/10 EllipticK[49/100]] < 10^-15)|>]
