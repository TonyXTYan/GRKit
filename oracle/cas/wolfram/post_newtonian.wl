(* PN-1. TaylorT4's coefficients from the binding energy and the flux, for black holes with aligned spins.
   Every value should be True. a4 differs from the kit's by the 2PN flux of each spin's own field, `own`. *)
Module[{en, fl, dx, a, sub, n, chi, cs, cc, own, X2 = 1 - X1, y, nu, S, Z, d, h, L},
 en = 1 + y^2 (-3/4 - nu/12) + y^3 (14/3 S + 2 d Z) + y^4 (-27/8 + 19/8 nu - nu^2/24 - (2 S + d Z)^2) +
   y^5 ((11 - 61/9 nu) S + d (3 - 10/3 nu) Z) +
   y^6 (-675/64 + (34445/576 - 205/96 Pi^2) nu - 155/96 nu^2 - 35/5184 nu^3);
 fl = 1 + y^2 (-1247/336 - 35/12 nu) + y^3 (4 Pi - 4 S - 5/4 d Z) +
   y^4 (-44711/9072 + 9271/504 nu + 65/18 nu^2 + 8 S^2 + 8 d S Z + (33/16 - 8 nu) Z^2) +
   y^5 ((-8191/672 - 583/24 nu) Pi + (-9/2 + 272/9 nu) S + d (-13/16 + 43/4 nu) Z + h) +
   y^6 (6643739519/69854400 + 16/3 Pi^2 - 1712/105 EulerGamma - 856/105 L +
      (-134543/7776 + 41/48 Pi^2) nu - 94403/3024 nu^2 - 775/324 nu^3) +
   y^7 Pi (-16285/504 + 214745/1728 nu + 193385/3024 nu^2);
 dx = Series[fl/(D[y^2 en, y]/(2 y)), {y, 0, 7}];
 sub = {h -> -(1/4) (X1^3 (c1 + 3 c1^3) + X2^3 (c2 + 3 c2^3)), S -> X1^2 c1 + X2^2 c2, Z -> X2 c2 - X1 c1, d -> X1 - X2, nu -> X1 X2};
 a = Table[SeriesCoefficient[dx, k] /. sub, {k, 0, 7}];
 n = X1 X2; chi = c1 X1 + c2 X2; cs = c1 + c2; cc = c1 c2;
 own = (X1^2 c1^2 + X2^2 c2^2)/16;
 AssociationThread[{"a0", "a1", "a2", "a3", "a4", "a5", "a6 without spin", "a7 without spin"},
  Expand[# ] === 0 & /@ ({a[[1]], a[[2]], a[[3]], a[[4]], a[[5]], a[[6]], a[[7]] /. {c1 -> 0, c2 -> 0}, a[[8]] /. {c1 -> 0, c2 -> 0}} -
     {1, 0, -743/336 - 11/4 n, 4 Pi - 113/12 chi + 19/6 n cs,
      34103/18144 + 5 chi^2 + n (13661/2016 - cc/8) + 59/18 n^2 + own,
      -Pi (4159/672 + 189/8 n) - chi (31571/1008 - 1165/24 n) + cs (21863/1008 n - 79/6 n^2) - 3/4 chi^3 + 9/4 n chi cc,
      16447322263/139708800 - 1712/105 EulerGamma + 16/3 Pi^2 - 856/105 L + n (451/48 Pi^2 - 56198689/217728) + 541/896 n^2 - 5605/2592 n^3,
      -Pi (4415/4032 - 358675/6048 n - 91495/1512 n^2)})]]
