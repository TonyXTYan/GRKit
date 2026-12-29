# Proofs about GRKit's algorithms

Lean 4 proofs of what GRKit's closed forms, enclosures, elliptic functions and searches claim. Nothing else in GRKit needs Lean.
Lean and Mathlib are v4.36.0. Two other sets of proofs come in through Lake, pinned in [`lakefile.toml`](lakefile.toml):

- [SRKit's `lean/`](https://github.com/TonyXTYan/SRKit/tree/claude/dev/lean), for what both kits use: Kerr's closed forms, bisection, the bracketed search, the
  integer square root;
- [`physlib_Relativity`](https://github.com/TonyXTYan/physlib_Relativity), for general relativity that is not about a kit. `RaySweep.lean` uses its Schwarzschild lapse, and the
  coverage map cites its photon sphere and its theorems on which rays escape.

**What a proof here means.** Lean checks mathematics about definitions copied from the code by hand. It does not check that the
Rust, JavaScript or GLSL implements them: [`bridge/compare.py`](bridge/compare.py) holds the compiled code against the same
definitions on random inputs, which is sampling and not proof. Unless a line says otherwise the statements are over the real
numbers and say nothing about `f64` rounding. The interval and ball files are the exception: they are about the integers and
binary64 numbers that the code computes with. There is no `sorry`, and no axiom beyond Lean's three standard ones.

## Coverage

[`coverage.tsv`](coverage.tsv) lists every `pub fn` with its status, the theorems that cover it and what they leave out.
`python3 lean/scripts/coverage.py` counts it, checks that each theorem and function named exists, and lists the public
functions that have no row yet.

| | proved | part | open | coverage | plumbing | unsuited |
|---|---|---|---|---|---|---|
| without `grkit-exotic` and `grkit-web` | 259 | 28 | 56 | 76% | 136 | 135 |
| `grkit-exotic` | 0 | 0 | 23 | 0% | 19 | 30 |
| `grkit-web` | 3 | 1 | 23 | 11% | 19 | 11 |
| all | 262 | 29 | 102 | 67% | 174 | 176 |

*Proved* means that the mathematics the function computes is a theorem, not that the Rust is verified or that `f64` is accurate;
the last column of the map says what is left out. *Part* means some of what it claims. *Unsuited* functions are fits, image
loops and GPU previews, where a test is the right check. Coverage is proved / (proved + part + open). Most of the open ones are of
low value: double-double arithmetic, for which the kit claims no bound; drivers of adaptive integrators; two weak-deflection
series; following a ray or a body, whose conserved quantities are proved and whose steps are not. The 23 of `grkit-exotic`
(pictures of white holes and warp bubbles) are new: derived in SymPy, with no Lean proof yet. The 32 of `grkit-waves` (gravitational waves past the Earth) are new
too: the main ones are derived in SymPy (`WAV`) and the detectors compared with LALSuite. Of the 23 of `grkit-web`, 18 put functions from the crates above together for the labs on
the site, and are held against closed forms and quadratures. The other five are the energy generator's, derived in SymPy (`GEN` in `oracle/cas/`).

## What is proved

**One light ray per swept angle** (`RaySweep.lean`; `grkit-arrival::image`, `grkit-schwarzschild::image`). With $y=r_p/r$, $\varepsilon=2m/r_p$,

```math
\phi=\int_{r_p/r}^{1}\frac{dy}{\sqrt{1-y^2-\varepsilon(1-y^3)}}.
```

Lowering the periapsis `r_p` widens the range and raises the integrand, so the sweep rises (`sweepTurning_strictAnti`). On the
branch that does not turn, $d\phi/dr$ rises with `b` (`sweepDirect_strictMono`). The branches meet at the grazing ray, so a sweep fixes
the ray (`ray_unique`). This is the assumption that `grkit-arrival` states as not proved. That a ray *exists* is what the code's
own bracket shows.

**The certified arrival, end to end** (`Interval.lean`, `Quadrature.lean`, `CertifiedArrival.lean`, `Roots.lean`). If `x` is a float nearest to `z`, then
`z` lies between the floats either side of `x`, so stepping one float outwards encloses, at every size, subnormals and overflow
included; `+ − × ÷ √`, `hull`, `powi` and `pi()` hold the exact result (`Ivl.mem_*`). The Taylor recurrences keep the true
coefficients inside, hence `integrate_mem`, whatever the adaptive splitting decides. Then the bisection's invariant
(`bracket_spec`), the two branches of `image` (`turning_ray`, `direct_ray`: the ray is unique and every returned interval holds its
value) and the tick decision over whole numbers (`arrival_sound`). `three_m`: the code's enclosure holds `3m`.

**Balls** (`Balls.lean`, `BallTools.lean`, `BallFunctions.lean`; `grkit-prec`, integers). A midpoint of exactly `P` bits and a 64-bit radius rounded up:
every sum, difference, product, quotient and square root holds the exact result (`mem_add` … `mem_sqrt`), and `le_i64` answers
only when the answer is certain. The same for `exp`, `ln`, `sin`, `cos`, `atan`, `π`, hulls and widening, wherever the series'
stopping tests fall. The stored digits of `ln 2` are right to the last of the 130 used (`ln2_digits`). `Subnormal.lean`: conversions
below $2^{-1022}$ round once, and the range test of the fixed-point conversion refuses exactly what does not fit.

**Elliptic integrals** (`Carlson.lean`, `CarlsonSeries.lean`, `Elliptic.lean`, `Mean.lean`, `Legs.lean`, `Captured.lean`), defined as the integrals they are, since Mathlib has none.
Duplication is a change of variable (`rf_duplication`, `rj_duplication`); the closing polynomial is within $\varepsilon^6/4$ and $3\varepsilon^6$, below
$2^{-53}$ at the kit's stopping rules; Legendre's `F, K, E, Π` by $t=\sin^2\phi/\sin^2\theta-1$; the light sweep in Schwarzschild follows
(`sweep_cubic`), and so does the azimuth of one leg between two radii, with nothing subtracted (`Legs.sweep_leg`, DLMF 19.29.4).
For a captured ray the leg is integrated in a variable that flattens the photon sphere's peak (`Captured.captured_leg`, `asinh_gap`).
`certified`: `K` and `E` from the arithmetic–geometric mean lie in the balls the code returns, wherever its loop stops, for $0\le m<1$.

**Jacobi's functions and the theta series** (`Jacobi.lean`, `Theta.lean`). Landen's descent; the differential equations fix `sn`, `cn`, `dn`. `sn_theta`:
for $0<m<1$ and every `u`, the sine of the angle at which $F(\phi\mid m)=u$ is $\frac{\theta_3}{\theta_2}\frac{\theta_1(v)}{\theta_4(v)}$, $v=\pi u/(2K)$, $q=\exp(-\pi K'/K)$.
`U_cut`, `T_cut` are the two tails the kit adds to its radius.

**Kerr's light** (`Kerr.lean`, `KerrRays.lean`, `Radius.lean`, `Roots.lean`). The Hamiltonian separates and Carter's constant is conserved. The launch from a
ZAMO, the quartic and Ferrari's roots; Mino time to infinity is $2R_F(U^2,V^2,W^2)$ for four real roots, two, or none
(`mino_four`, `mino_two`, `mino_none`); the polar motion is `cn` or `dn` (`polar_cn`, `polar_dn`); the radius at a disc crossing is a
rational function of $\operatorname{sn}^2$ or `cn` that obeys $\left(\frac{dr}{d\tau}\right)^2=R(r)$ (`four`, `two`, `none`). `t` and `φ` along bound orbits
(`partial_fractions`, `brackets`). `KerrStep.lean`: the equations of motion and the Runge–Kutta table of the precision tests.

**Radial azimuth panels** ([`KerrPanels.lean`](GRKitChecks/KerrPanels.lean),
[`KerrIntegral.lean`](GRKitChecks/KerrIntegral.lean)). In exact arithmetic, suppose every listed singularity stays at
distance at least $d>0$ from an inner leg of length $L>0$, with $\kappa>1$. Each proposed width is at least
$2d/(\kappa+1)$. If $\lceil L(\kappa+1)/(2d)\rceil\le 201$, that ceiling bounds the panel count and the guard at
`k = 200` cannot force an oversized panel. A trace uses at most two such legs and a far panel, or one leg and at
most two far panels. Even if the guard intervenes, the bound is 403 panels or 6,448 node evaluations, 25,792 in
fine mode. This counts every SIMD lane of the remainder integral.

On $[-1,1]$ the exact moments of the stored binary64 rule differ from the integrals of monomials through degree 31
by at most $D=31\times 10^{-18}$ (`moment_error`, rational arithmetic). Degree 18 exceeds $30\times10^{-18}$,
and the constant moment has signed defect $-3/2^{57}$ (`stored_defects`). If the transformed integrand is within
$\varepsilon$ of a polynomial with coefficients $c_j$, the absolute error for half-width $h$ is bounded by

```math
h\left((4+D)\varepsilon + D\sum_{j=0}^{31}|c_j|\right)+\eta.
```

Here $\eta$ must cover node placement, evaluation, summation and scaling. For a smooth physical integrand $g$ with
$|g^{(32)}|/32!\le M$ on the panel, `smooth_panel_error` uses $\varepsilon=Mh^{32}$. This gives a truncation term
proportional to $h^{33}$ per panel. With a common $M$, splitting into $n$ equal pieces divides this term by
$n^{32}$ (`subdivision_error`). Fine mode uses $n=4$. Each piece has its own coefficient sum and arithmetic
error. `leg_error` accounts for repeated legs and final summation. The ellipse alone supplies neither $M$ nor $\eta$.

Run `python3 lean/bridge/compare.py kerr_panels` for the stored table, power integrals through degree 32 and
independent radial integrals with and without a turn. The Rust tests exercise forced widths and count nodes
on both refinement levels.

**Metrics** (`Tensor.lean`, `Statics.lean`, `Gaps.lean`, `Tables.lean`). For any metric: the 4 × 4 inverse, Christoffel symbols, $g^{\mu\nu}p_\mu p_\nu$ conserved by
`geodesic_rhs`, dual numbers. Reissner–Nordström, Kottler, isotropic coordinates, the Ellis wormhole. `bl_to_ks_metric`: the change of
chart carries the Kerr–Newman metric to its Kerr–Schild form. Splines ($C^2$), Page and Thorne's disc flux from the orbits' `E` and `L`,
256-bit positions, escalation.

**SRKit's gravity patch for light, measured against the exact rays** (`Statics.lean`, `Lensing.lean`; `grkit-match`). Its closed forms, that the swept
angle is monotone in the impact parameter on both branches, and its bend, $4x+2\pi x^2+(32/3)x^3+O(x^4)$ with $x=m/b$.

**Searches and tables** (`Images.lean`, `Integrators.lean`). Chandrupatla's search always holds a root in its bracket (`keeps`, `run_spec`), and the
variables that keep light times near the photon sphere free of cancellation. All 17 order conditions for the propagated
Dormand–Prince solution, the 8 up to order 4 for the embedded one, and that it fails at order 5.

**DOP853** (`HighOrder.lean`; `grkit-metric/ode.rs`). `order8`: on the decimals in the source every one of the 200 order conditions up to order 8 holds to
$5\times10^{-16}$; `error5`, `error3`: the two error rows vanish up to order 5 and order 3. In whole numbers, by Lean's kernel, over every rooted tree.

**White holes and throats** (`Kruskal.lean`, `RadialFall.lean`, `Throats.lean`; `grkit-bridges`). `pullback`: `−F dU dV` is Schwarzschild's metric. `regions`: no causal
curve joins the two exteriors, and none enters the white hole. The body that leaves one hole and falls into the other falls freely all the
way, horizons included (`cycloid_radius`, `cycloid_fall`, `cycloid_null`). With charge, the time to a radius in its three forms (`free`, `bound`, `just_bound`).
For any throat, the matter is conserved (`balance`) and breaks the null energy condition where the sphere is smallest, whatever the clocks do (`null_energy`).

**Warp bubbles** (`Warp.lean`; `grkit-warp`, a toy geometry). `null_momentum`, from which every shift follows; Natário's flow has no divergence (`divergence_free`); both
flows' energy density is nowhere positive (`energy_density`, `never_positive`); the horizon's rate, the Mach cone's start and angle, the profiles.

**Signs** (`Conventions.lean`). Which product of Misner, Thorne and Wheeler's three signs each object changes by, from how it is built.

## Assumed, or not covered

- **Hypotheses.** That processor and compiler follow IEEE 754 round-to-nearest (`Arith`). For `exp`, `sin` and `cos` of a ball: that the
  multiple of `ln 2` or $\pi/2$ picked in `f64` leaves at most 1. For the square root of a ball: that the integer root's starting guess
  is not too small. For the direct branch of `image`: that its bracket starts below the grazing ray's impact parameter, as the code
  has it.
- **Tested only.** That Chandrupatla's search ends within its 200 steps (at most 152 on 580 000 functions, random and made to be hard);
  step control and convergence of the integrators. The actual error in the radial part of $\phi$ is still tested
  on rays. Uniform approximation and floating-point budgets for these Kerr integrands remain open.
- **Cited.** Butcher's theorem behind order conditions; Gragg's, that the midpoint rule errs in even powers only.
- `f64` rounding outside `grkit-arrival` and `grkit-prec`.
- That the metrics solve Einstein's equations, and what matter a throat or a bubble needs: SymPy, from the curvature (`oracle/cas`).
- The JavaScript and GLSL copies of the renderers.

## What turned up

Two faults in the code, both mended since:

- `KerrNewman::isco_kerr` ignored the sign of the spin. For $a<0$, a hole that spins in `−φ`, `photon_orbit_kerr(true)`,
  `circular_energy_kerr(r, true)` and `circular::isco(…, true, …)` all mean orbits in `+φ`, but `isco_kerr(true)` meant orbits with
  the spin: at $a=-0.5$ it gave 4.233 for 7.555. Now `isco_signed` holds for either sign.
- `Schwarzschild::sweep_between` lost its digits for $b\le b_c$ when the leg was short in $1/r$: near the hole by a few parts in $10^4$
  at $r_2=r_1(1+10^{-12})$, far out by more than the azimuth itself. The end points were subtracted after they had been rounded; now
  their distance comes from the radii.

One limit left as it is: `time_between`, and `grkit-match`'s `sweep_between` for $b\le2m$, still lose digits on such legs.

## Checking

With [elan](https://github.com/leanprover/elan), which fetches the pinned Lean by itself, in this folder:

```sh
lake exe cache get                        # Mathlib, already built; without it the build takes most of an hour
lake build                                # these proofs, and the parts of SRKit's and physlib_Relativity's they use
lake env lean scripts/CheckAxioms.lean    # fails on `sorry` or any axiom beyond Lean's three standard ones
```

Without Lean, from the top of the repository, submodule included:

```sh
python3 lean/bridge/compare.py            # the code against the formulas, some seconds; needs cargo and mpmath
python3 lean/scripts/coverage.py          # the map against the theorems and the source
```

[`lean.yml`](../.github/workflows/lean.yml) checks the proofs on GitHub when they change, and [`ci.yml`](../.github/workflows/ci.yml) runs the last two with the
tests. `bridge/model.py` is the Lean definitions written out in Python by hand. If a definition changes in one, change it in the other.

## Where they came from

These files were written on 23 December 2026 in `physlib_Relativity`, in
[`PhysLibRelativity/Kits`](https://github.com/TonyXTYan/physlib_Relativity/tree/cadcb9e/PhysLibRelativity/Kits), and moved here with every statement unchanged.
`Legs.lean`, `Captured.lean`, `HighOrder.lean`, `Kruskal.lean`, `RadialFall.lean`, `Throats.lean`, `Warp.lean` and `Conventions.lean` were written here, as the code gained what they are about. The others' history is there, up to commit `cadcb9e`, with the
notes on what the proofs turned up: `3m` rounded before it was trusted, a search that could swing for ever, and two conversions
that rounded twice, all mended since.
