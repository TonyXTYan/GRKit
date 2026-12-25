# Which numerical method for which job

The picks from the comparison in this directory, what they buy, how fast they run and what checked them. 23 December 2026.

Where an exact solution exists, use it: it beat every search and stepper tried, usually with a smaller worst case. Where none
exists, change the variable before changing the algorithm.

## The picks

Roughly in order of the time saved. Work is counted in evaluations of the function, force or integrand. The figures come from this
directory's `results/` unless a note says otherwise.

| | Job | Before | Pick | Work and accuracy |
|---|---|---|---|---|
| 1 | Close Newtonian passes (SRKit, `srkit-gravity`) | Yoshida 4, fixed step | leapfrog in the logarithmic Hamiltonian's time, extrapolated | `e = 0.9`: position to 6e-6 for 135 evaluations an orbit; Yoshida 4 is still 2e-2 out at 7,500 |
| 2 | 1PN pairs (SRKit, `srkit-gravity`) | Yoshida 4, implicit kick | the same stepper, with an auxiliary velocity | one method for both; Verner 9(8) also did well here |
| 3 | Complete `K` and `E`, wide precision (GRKit) | Carlson `R_F`, `R_D` | arithmetic-geometric mean | 256 bits: 601 to 13 multiplications, 178 to 8 divisions and roots |
| 4 | Azimuth and time of captured rays near `b_c` (GRKit) | adaptive Gauss-Kronrod | the same rule in a sinh variable | time: 9,155 to 586 evaluations on average (note a) |
| 5 | ISCO and photon orbit, any metric (GRKit) | bisection | Chandrupatla | 55 to 13 evaluations, same digits |
| 6 | Kepler's equation, elliptic (SRKit) | Newton | Markley's one-shot solution, residual rewritten | 1 evaluation; near periapsis the worst relative error falls from 6e-9 to 5e-16 |
| 7 | Thin-disc crossing (GRKit) | Newton search | Jacobi sn or cn, then one Newton step | 6.1 to 3 evaluations; worst case 150 to 3 |
| 8 | Lensed images (GRKit) | bisection in `b` | Chandrupatla in `ln(b/b_c − 1)` | 55 to 8 evaluations; right to order 40, where `b` itself ran out of digits |
| 9 | Light delay along a ride (SRKit) | bracketed Newton | one quadratic in `e^w` per burn, `w` the rapidity | distance 10, one way: 11.8 to 1.5 evaluations, worst case 152 to 3. Over the four rides tried: 11.8 to 14.1 before, 1.5 to 2.0 after (note b) |
| 10 | Light delay under steered thrust (SRKit) | bracketed Newton | the same quadratic, then one Newton step | 7.5 to 2 evaluations, always 2 |
| 11 | Azimuth of a Kerr ray (GRKit) | adaptive Gauss-Kronrod | 16-node Gauss-Legendre panels, sized by the nearest singularity | 150 to 420 evaluations down to 48 for sky rays 0.01 rad or more from the shadow's edge; at most 144 in 20,000 random rays (note c) |
| 12 | sn, cn, dn as `m → 1` (GRKit renderer) | Landen steps with arcsine | Bulirsch's form, no arcsine | worst relative error 7e-11 to 9e-14 |
| 13 | Long orbits by stepping, any metric (GRKit) | Dormand-Prince 5(4) | DOP853, as `integrate_high_order`, `trace_high_order` and `integrate_mino_high_order` | eleven runs of bound orbits: 3.1 to 5.9 times fewer evaluations at an error of 1e-6, 4.6 to 8.2 at 1e-8. Light passing once gains nothing at 1e-6 and 2 times at 1e-10. Added beside the old stepper; nothing calls it by default (note d) |

Notes, for figures measured on the kits' own code after the picks were built:

* **a** 60 captured rays with `b` within 1e-13 to 1e-2 of `b_c`, relative, counted for GRKit commit c39e78f. One such ray in
  `results/quadrature.csv`, 1e-12 inside `b_c`, goes from 2,835 to 495.
* **b** The built version tests the piece of the ride first and takes 1.2 evaluations on average over its own 6.4 million random
  cases (SRKit commit bc849ac), a different mix from the four rides here.
* **c** The renderer's own integrand: `cargo run --release -p grkit-render --example kerr_cost` prints the counts for old and new
  code alike, up to 1e-12 rad from the edge (810 to 870 before, 112 after). The bound of 144 is from the test
  `panels_resolve_every_ray` in `kerr_simd.rs`. The checks LEN-10 and KER-11 below compare values with references; they count nothing.
* **d** `cargo run --release --bin long_orbits`, on the code as built; see "Which long orbits gain" below.

One more change goes with 9: a bracketed Newton search tests its step before its bracket. At the root, rounding puts the next point
on the bracket's edge, and the old order read that as an escape and started again from the middle.

Already the best choice, and kept: bracketed Newton for light from a circling source, Dormand-Prince 5(4) in the merger
renderer, the closed form for bound Kerr orbits, Kerr-Schild coordinates for falls to a horizon, and theta series for many sn
values at one wide-precision `m`.

## Which long orbits gain

Pick 13 against the old stepper at the same final error: how many times fewer evaluations. Five bound Kerr orbits over 200 radial
periods, against the closed form, each in Mino time and in proper time; one Kottler orbit over a proper time of 10,000 `M` and two light
rays past a Kerr hole, against 128-bit runs. All are in `results/long_orbits.csv`.

| Final position error, relative | 1e-2 | 1e-4 | 1e-6 | 1e-8 | 1e-10 |
|---|---|---|---|---|---|
| Kerr, `r` 6 to 10, `a` 0.9 | 1.6 to 1.7 | 2.3 to 2.6 | 3.4 to 4.4 | 5.3 to 7.2 | not reached by the old |
| Kerr, `r` 5 to 45, `a` 0.9 | 1.6 to 2.6 | 3.1 to 3.9 | 3.6 to 5.9 | 5.7 (Mino time: not reached by the old) | not reached by the old |
| Kerr, `r` 12 to 18, `a` 0.6, against the spin | 2.1 to 2.2 | 2.8 to 3.1 | 4.3 to 5.0 | 6.6 to 8.2 | not reached by the old |
| Kerr, `r` 100 to 102, `a` 0.5 | 1.8 to 2.2 | 2.7 to 3.8 | 3.8 to 4.3 | 6.2 to 7.3 | 10.6 to 15 |
| Kerr, `r` 3 to 12, `a` 0.9 | 1.7 to 2.6 | 2.1 to 3.3 | 3.1 to 4.9 | 5.0 to 7.5 | not reached by the old |
| Kottler, `r` 7.0 to 13.5 | 1.2 | 2.4 | 3.1 | 4.6 | 7.8 |
| Light passing a Kerr hole once | | 0.8 | 1.0 to 1.1 | 1.4 to 1.5 | 2.0 to 2.2 |

"Not reached" is for `rtol` down to 1e-14. Time falls by about as much as evaluations, since almost all of it is the right-hand side; the
times in the file are from a shared machine and scatter by up to half.

* **Gains**: orbits of many periods followed to 1e-4 or better, in any metric.
* **Does not gain**: light that passes once, unless wanted to 1e-8 or better; the merger renderer, at `rtol` 1e-6
  (`results/geodesics_merger.csv`), which keeps Dormand-Prince. A bound Kerr orbit needs no stepping at all: `kerr_cf` gives it exactly.
* **Why not Verner 9(8)**, which mostly needs up to 1.6 times fewer evaluations still: its error estimate drowns in rounding first. At
  `rtol` 1e-14 it took 2.5 million evaluations on one orbit where DOP853 took 0.32 million, and on another it had not finished after
  29 million where DOP853 took 0.26 million. DOP853 finished every run here down to 1e-14; at 1e-15 it can stall too.

## Three corrections

**48 fixed nodes are not enough for the Kerr azimuth.** `results/kerr_phi_rules.csv` suggests that they are, on turning rays in
the benchmark's variable. On the renderer's own integrand they are up to 1.6e-2 rad off, for a camera thousands of `M` away or a
spin near 1. The integrand is singular at the other roots of `R` and at the horizons, and those move with the ray. Pick 11 makes
each panel as long as the Bernstein ellipse through the nearest of them allows.

**Fewer evaluations can take longer.** The sinh variable of pick 4 was first used for times from a periapsis too. It needed fewer
nodes there, but each costs an exponential, and those times became twice as slow. They are back in the old variable.

**At 1,024 bits, pick 3 needs a longer π.** `K = π/2M` is only as good as π, which GRKit computes at 512 bits. Carlson's integrals
do not use it. So on its own branch the new code keeps 505 bits of `K` and `E` at 1,024 where the old kept 1,012 or more. The
enclosures are right, only wide; `results/special_wide.csv` shows the same, 504.8 against 997.3. The branch
`claude/wide-metric-2026-12-23` gives π its full width. With both, the new code keeps 1,015 bits and is still 13 times faster, 6.3 ms
to 0.48 ms, so the two belong together, and `claude/dev` has both. Up to 512 bits nothing is lost.

## Old and new code, timed

Native builds, one thread, one cloud machine shared with others. Trust the ratios more than the times: another machine the same day
gave the same ratios within about 30%. Old is SRKit `main` (e43cb08) and GRKit `claude/dev` (4479c85). New is
`claude/cas-checks-methods-2026-12-23` in each kit (ff6ec91 and c4eee68), which holds every pick built. Best of five runs;
`results/timing.csv` has them all. The machine was shared, and in some jobs, the wide elliptic ones above all, the slowest run took
up to twice the best (`old_spread`, `new_spread`); the best of five repeated within a few per cent. The JavaScript and WebAssembly builds were not timed.

| Pick | Job | Old | New | Times faster |
|---|---|---|---|---|
| 1 | Newtonian pair, `e = 0.9`, one orbit, error 1e-8 (old: 8e-8) | 4.9 ms | 0.018 ms | 280 |
| 2 | 1PN pair, `e = 0.6`, one orbit, error 5e-9 after 100 | 36 ms | 0.20 ms | 180 |
| 3 | Elliptic set-up, 256 bits | 335 µs | 38 µs | 8.7 |
| 3 | Elliptic set-up, 512 bits | 1.27 ms | 0.13 ms | 9.8 |
| 4 | Light time, captured ray near `b_c` | 291 µs | 23 µs | 13 |
| | Light time, other rays | 1.7 µs | 1.9 µs | 0.9 to 1.0 |
| 5 | Photon orbit and ISCO | 21.6 µs | 5.1 µs | 4.2 |
| 6 | Kepler near periapsis, `1 − e` from 1e-8 to 0.1 | 0.36 µs | 0.098 µs | 3.7 |
| 6 | Kepler, `e < 0.95` | 0.16 µs | 0.11 µs | 1.4 |
| 7 | Disc crossing | 1.28 µs | 0.42 µs | 3.1 |
| 8 | Lensed image, order 0 | 19.9 µs | 7.3 µs | 2.7 |
| 8 | Lensed image, order 4 | 28.9 µs | 12.2 µs | 2.4 |
| 9 | Light delay along a ride | 1.06 µs | 0.39 µs | 2.7 |
| 10 | Light delay, steered thrust | 3.0 µs | 1.2 µs | 2.5 |
| 11 | Kerr ray to the sky | 3.0 µs | 1.6 µs | 1.9 |
| 11, 12 | Kerr frame, 480 × 270 | 0.40 s | 0.20 s | 1.9 |

For the pairs, old is Yoshida 4 with a step small enough to reach about the same error. It has to be that small everywhere to
survive periapsis.

To repeat it, with four checkouts:

```sh
python3 timing/run.py SRKIT_OLD GRKIT_OLD SRKIT_NEW GRKIT_NEW
```

## What checked each pick

* **Lean** proofs are in [physlib_Relativity](https://github.com/TonyXTYan/physlib_relativity/tree/45f730d0e20f1f4872fea4c5f4436d1359198b7b/PhysLibRelativity/Kits),
  function by function in `coverage_new.tsv`: 38 of the 49 new or rewritten functions. They prove the mathematics over exact
  numbers, not the compiled Rust.
* **SymPy and mpmath** checks are in `oracle/cas` of [SRKit](https://github.com/TonyXTYan/SRKit/tree/ff6ec9138f8a1893f26ab575e47b8af1c2552ef9/oracle/cas) and
  [GRKit](https://github.com/TonyXTYan/GRKit/tree/c4eee68f7b253619653b1e9950901d9a3fdd406e/oracle/cas). They derive the formulas and compare the compiled code
  with independent numbers.
* **Wolfram** is an optional third route. Nothing rests on it alone: each entry below repeats the SymPy or mpmath check beside it.
* **CI**: the kits' own tests pass on GitHub on every method branch.

| Pick | Lean | SymPy and mpmath | Wolfram |
|---|---|---|---|
| 1 Close passes | two bodies stay exactly on their orbit, and steps reverse exactly; the extrapolation in part | GRA-7, GRA-8 | GRA-7: the two-body step |
| 2 1PN pairs | no | GRA-9: numbers only | no |
| 3 Wide `K`, `E` | the enclosures, wherever the loop stops | ELL-8 | ELL-8: the mean and the sum, not the bounds |
| 4 Captured rays | the variables and integrands | LEN-10 | no |
| 5 ISCO, photon orbit | in part: the bracket always holds a root | NUM-6, LEN-9 | no |
| 6 Kepler | within 1e-16 of the root, relative, for `0 ≤ e < 1` | KIN-7 | KIN-7 |
| 7 Disc crossing | the closed form and the correction | KER-10, KER-11 | KER-10: no real root only |
| 8 Lensed images | in part: one ray per order | LEN-10, NUM-6 | LEN-10: one image of order 4 |
| 9 Rides | yes | KIN-8, KIN-9 | KIN-8 |
| 10 Steered thrust | yes | KIN-8, KIN-9 | KIN-8 |
| 11 Kerr azimuth | the length of the panels | KER-11 | no |
| 12 sn, cn, dn | yes | ELL-7 | ELL-7 |
| 13 Long orbits | no | no | no |

Tested, not proved:

* rounding in f64, everywhere;
* the choice of steps in close passes, and that the extrapolated error has only even powers of the step;
* the error of the 16-node rule on a panel, `ρ^−32` from the literature;
* that the new root search closes its bracket within its 200 steps.

Pick 13 rests on tests alone: the order conditions of its table and its measured order (`dop853.rs` and `high_order.rs` in `grkit-metric`),
and the exact Kerr orbits and a 128-bit Kottler orbit (`long_orbits.rs` in `grkit-prec`).
