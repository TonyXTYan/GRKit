(* ELL-1, ELL-5 and ELL-6. Legendre's integrals as Carlson's, and the kit's own numbers (references.wl, written by
   `python3 oracle/cas/run.py --references`) against Wolfram's functions. Every value should be True. Needs version 12.3 or later. *)
Module[{ref, id, near, ks},
 near[u_, v_, tol_] := Abs[u/v - 1] < tol;
 ks = {{7/10, 3/10, 1/5}, {13/10, 9/10, -2}, {3/2, 1/100, 1/2}};      (* amplitude, parameter m, characteristic n *)
 id = Flatten[Table[With[{s = Sin[k[[1]]], c = Cos[k[[1]]]^2, m = k[[2]], n = k[[3]]}, With[{d = 1 - m s^2}, {
     near[N[EllipticF[k[[1]], m], 40], N[s CarlsonRF[c, d, 1], 40], 10^-35],
     near[N[EllipticE[k[[1]], m], 40], N[s CarlsonRF[c, d, 1] - m s^3/3 CarlsonRD[c, d, 1], 40], 10^-35],
     near[N[EllipticPi[n, k[[1]], m], 40], N[s CarlsonRF[c, d, 1] + n s^3/3 CarlsonRJ[c, d, 1, 1 - n s^2], 40], 10^-35]}]], {k, ks}]];
 ref = Get[FileNameJoin[{DirectoryName[$InputFileName], "references.wl"}]];
 Join[<|"Legendre as Carlson" -> (And @@ id)|>,
  Association[(#[[1]] -> With[{f = #[[2]]}, And @@ (near[SetPrecision[Last[#], 40], f @@ SetPrecision[Most[#], 40], 2*10^-14] & /@ #[[3]])]) & /@ {
     {"carlson_rf", CarlsonRF, ref["num.rf"]}, {"rj", CarlsonRJ, ref["ell.rj"]},
     {"legendre_k", EllipticK, ref["num.k"]}, {"legendre_f", EllipticF, ref["num.f"]},
     {"sn", JacobiSN[#2, #1] &, ref["sn"]}, {"cn", JacobiCN[#2, #1] &, ref["cn"]}, {"dn", JacobiDN[#2, #1] &, ref["dn"]}}]]]
