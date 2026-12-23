# grkit-prec

Number types for GRKit's space and time, behind one trait (`Scalar`), and a benchmark that runs them all on the
same general-relativity problems. Built to answer Tony's question of 17 Dec 2026: which number types can track
very small space and time scales over times far longer than the age of the universe, fast for games and rendering
and certified for science.

| type | path | bits | what it is |
|---|---|---|---|
| `f32`, `f64` | fast | 24, 53 | IEEE, with `libm` for `ln` so every platform gives the same bits |
| `Dd` | fast | ~106 | double-double (Dekker/QD), no FMA |
| `BigF<W>` | fast | 128, 256, 512, 1024 | the ball's midpoint arithmetic with no radius: a deterministic big float |
| `Iv` | certified | 53 | `f64` interval, widened one ulp per operation |
| `Ball<W>` | certified | 128, 256, 512, 1024 | midpoint–radius ball on `bnum`, pure Rust |
| `MpIv<P>` | certified | any | MPFR interval (feature `mpfr`, LGPL) |
| `ArbBall<P>` | certified | any | Arb ball from FLINT 3 (feature `arb`, LGPL) |
| `cells::CellPos` | positions | i128 + 53 | integer cell plus `f64` offset |
| `cells::Fixed` | positions | 256 (128 fractional) | fixed point, exact sums |

A certified type answers "is this value ≤ n?" only when its enclosure proves it, so a proven answer is the true
answer on every machine. `decide::escalate` tries `Iv`, then `Ball` at 128, 256 and 512 bits, then a tie rule that
answers "not yet".

```sh
cargo test -p grkit-prec --release                       # pure Rust, what CI runs
cargo test -p grkit-prec --release --features mpfr,arb   # needs libgmp, libmpfr, libflint 3
cargo run --release -p grkit-prec --example bench [--features mpfr,arb] [-- quick]
cargo run --release -p grkit-prec --example arrival -- 3 0 10 0 0 11
cargo run --release -p grkit-prec --example kerr_cf      # closed-form Kerr orbit: cost and bits to 10^30 orbits
cargo run --release -p grkit-prec --example wide_metric  # metric, curvature and rays: cost, and f64 at the horizon
```

## Closed-form Kerr orbits

`kerr_cf::KerrCf<S>` gives `r, z = cos θ, t, φ` of a bound Kerr geodesic at any Mino time `λ`, in closed form
(Fujita and Hikida 2009): `r` and `z` from Jacobi `sn`, `t` and `φ` from incomplete elliptic integrals in Carlson
form. It is written once over `real::Real`, so `S = f64` is the fast path and `S = Ball<W>` is certified. Whole
periods are counted exactly and only the remainder is evaluated, so the ball radius grows linearly with time
instead of exponentially. The Carlson integrals use a few duplication steps and then a series with a proven tail
bound. Results: `.ai/sessions/2026-12-17-claude-kerr-closed-form/README.md` and, for the series,
`.ai/sessions/2026-12-17-claude-carlson-series/README.md`.

## Curved spacetime in wide types

`metric` implements `grkit-metric`'s scalar trait for `Ball<W>` and `BigF<W>`, so one source gives `f64`, 128, 256, 512
and 1024 bits.

| | `Ball<W>` | `BigF<W>` |
|---|---|---|
| g, g⁻¹, ∂g, Γ, Riemann, Ricci, Kretschmann, geodesic equations, mass shell, E, L, 𝒬, circular orbits | certified: encloses the exact value | digits, no proof |
| stepped geodesics (`trace_wide`, `ode::extrapolate`) | does not compile, on purpose | digits, no proof |

- **Why no stepped balls.** A ball put through an integrator would cover the rounding but not the truncation error, so it
  would claim to hold a geodesic that it may miss. The integrators ask for `Approximate`, which `Ball` does not
  implement. For a bound Kerr orbit certified at any time use `kerr_cf`; for anything else check a run against one with
  a smaller tolerance and a wider type.
- **Exact parameters.** The certificate is for the metric whose M, a, Q, Λ are exactly the stored `f64`s. For a/M = 9/10
  exactly, take M = 10, a = 9 and scale the lengths.
- **Bits lost.** 5 to 25 of P at ordinary points. At r₊ + ε in Boyer–Lindquist coordinates, Γ loses about log₂(1/Δ),
  Riemann twice and Kretschmann about five times that, because the components carry powers of 1/Δ; in Kerr–Schild
  coordinates nothing extra is lost. The balls report it either way.

Where it matters (Kerr, θ = 1; `examples/wide_metric.rs`):

| case | `f64` | wide |
|---|---|---|
| K at r₊ + 2⁻²⁴ M ≈ r₊ + 6e-8 M, a = 0.9, Boyer–Lindquist | 4 % off | `Ball<8>`: 148 bits proven |
| K at r₊ + 2⁻³² M | wrong by a factor of 10⁵ | `Ball<8>`: 116 bits proven |
| t of an infalling principal null ray to r₊ + 2⁻¹⁶ M, a = 1 − 2⁻⁴⁰, t = 1.2e5 M | 750 M off at best | `BigF<8>`: 2e-30 M off |
| the same ray to r₊ + 2⁻²⁴ M | no tolerance reaches the end | `BigF<8>`: 4e-27 M off |

Cost against `f64` (one VM, indicative): Γ or the geodesic equations take about 300× at 128 bits, 500× at 256, 1,500× at
512 and 7,000× at 1024, half of it or more in `sin` and `cos`. The `f64` path itself did not slow down.

Checked against `oracle/wide_metric_ref.py`, which shares no code or formulae with the Rust (symbolic derivatives, LU
inverse, Riemann from second derivatives of g, mpmath to 320 digits): 7 points, 5 metrics, up to 1024 bits. The stepped
orbits are checked against logarithms (principal rays), quadratures of Carter's equations (Kerr–Newman) and `kerr_cf`.

Not covered: `Dd` and `Iv` (no `sin` or `cos`), the MPFR and Arb types (not `Copy`), the closed-form scalars other than
the horizons (`isco_kerr`, `shadow_point` and so on stay `f64`), and the renderer.

## Licences

The default build is pure Rust (`bnum`, `libm`: MIT or Apache-2.0) under GRKit's MIT licence, and builds for
`wasm32`. The `mpfr` feature links MPFR and GMP through `rug` and `gmp-mpfr-sys`; the `arb` feature links FLINT.
All of these are LGPL-3.0-or-later (GMP is also available under GPL-2.0-or-later): a distributed binary that links
them must let its users relink against a modified copy of the library, which in practice means dynamic linking or
shipping object files. They are C libraries and do not build for `wasm32-unknown-unknown`. Both features are off
by default and off in CI.

Results, findings and recommendations: `.ai/sessions/2026-12-17-claude-number-types-build/README.md`.
