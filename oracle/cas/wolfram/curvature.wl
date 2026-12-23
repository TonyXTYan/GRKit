(* CUR-1 and CUR-2. Kerr is Ricci-flat with Henry's Kretschmann scalar; Reissner-Nordstroem and Kottler have theirs.
   Every value should be True. *)
Module[{curv, kerr, s, dl, w, rn, ko},
 curv[g_, x_] := Module[{gi = Together[Inverse[g]], ga, rie, low, up, n = 4},
   ga = Together[Table[Sum[gi[[i, l]] (D[g[[l, j]], x[[k]]] + D[g[[l, k]], x[[j]]] - D[g[[j, k]], x[[l]]]), {l, n}]/2, {i, n}, {j, n}, {k, n}]];
   rie = Together[Table[D[ga[[i, j, l]], x[[k]]] - D[ga[[i, j, k]], x[[l]]] +
       Sum[ga[[i, k, m]] ga[[m, j, l]] - ga[[i, l, m]] ga[[m, j, k]], {m, n}], {i, n}, {j, n}, {k, n}, {l, n}]];
   (* K = R^{ij}_{kl} R^{kl}_{ij}, so one raising is enough *)
   up = Together[Table[Sum[gi[[j, m]] rie[[i, m, k, l]], {m, n}], {i, n}, {j, n}, {k, n}, {l, n}]];
   {Together[Table[Sum[rie[[i, j, i, l]], {i, n}], {j, n}, {l, n}]],
    Together[Sum[up[[i, j, k, l]] up[[k, l, i, j]], {i, n}, {j, n}, {k, n}, {l, n}]]}];
 s = r^2 + a^2 z^2; dl = r^2 - 2 M r + a^2; w = 1 - z^2;   (* z = cos(theta) *)
 kerr = curv[{{-(1 - 2 M r/s), 0, 0, -2 M r a w/s}, {0, s/dl, 0, 0}, {0, 0, s/w, 0}, {-2 M r a w/s, 0, 0, (r^2 + a^2 + 2 M r a^2 w/s) w}}, {t, r, z, p}];
 rn = curv[DiagonalMatrix[{-#, 1/#, r^2/w, r^2 w}] &[1 - 2 M/r + q^2/r^2], {t, r, z, p}];
 ko = curv[DiagonalMatrix[{-#, 1/#, r^2/w, r^2 w}] &[1 - 2 M/r - L r^2/3], {t, r, z, p}];
 <|"Kerr is Ricci-flat" -> (Union[Flatten[kerr[[1]]]] === {0}),
   "Kerr's Kretschmann" -> (Together[kerr[[2]] - 48 M^2 (r^2 - a^2 z^2) (s^2 - 16 r^2 a^2 z^2)/s^6] === 0),
   "Reissner-Nordstroem's Kretschmann" -> (Together[rn[[2]] - (48 M^2/r^6 - 96 M q^2/r^7 + 56 q^4/r^8)] === 0),
   "Kottler's Kretschmann" -> (Together[ko[[2]] - (48 M^2/r^6 + 8 L^2/3)] === 0)|>]
