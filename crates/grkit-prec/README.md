# grkit-prec

Number types for GRKit's space and time, behind one trait (`Scalar`), and a benchmark that runs them all on the
same general-relativity problems. Built to answer Tony's question of 17 Dec 2026: which number types can track
very small space and time scales over times far longer than the age of the universe, fast for games and rendering
and certified for science.

| type | path | bits | what it is |
|---|---|---|---|
| `f32`, `f64` | fast | 24, 53 | IEEE, with `libm` for `ln` so every platform gives the same bits |
| `Dd` | fast | ~106 | double-double (Dekker/QD), no FMA |
| `BigF<W>` | fast | 128, 256, 512 | the ball's midpoint arithmetic with no radius: a deterministic big float |
| `Iv` | certified | 53 | `f64` interval, widened one ulp per operation |
| `Ball<W>` | certified | 128, 256, 512 | midpoint–radius ball on `bnum`, pure Rust |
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
```

## Closed-form Kerr orbits

`kerr_cf::KerrCf<S>` gives `r, z = cos θ, t, φ` of a bound Kerr geodesic at any Mino time `λ`, in closed form
(Fujita and Hikida 2009): `r` and `z` from Jacobi `sn`, `t` and `φ` from incomplete elliptic integrals in Carlson
form. It is written once over `real::Real`, so `S = f64` is the fast path and `S = Ball<W>` is certified. Whole
periods are counted exactly and only the remainder is evaluated, so the ball radius grows linearly with time
instead of exponentially. The Carlson integrals use a few duplication steps and then a series with a proven tail
bound. Results: `.ai/sessions/2026-12-17-claude-kerr-closed-form/README.md` and, for the series,
`.ai/sessions/2026-12-17-claude-carlson-series/README.md`.

## Licences

The default build is pure Rust (`bnum`, `libm`: MIT or Apache-2.0) under GRKit's MIT licence, and builds for
`wasm32`. The `mpfr` feature links MPFR and GMP through `rug` and `gmp-mpfr-sys`; the `arb` feature links FLINT.
All of these are LGPL-3.0-or-later (GMP is also available under GPL-2.0-or-later): a distributed binary that links
them must let its users relink against a modified copy of the library, which in practice means dynamic linking or
shipping object files. They are C libraries and do not build for `wasm32-unknown-unknown`. Both features are off
by default and off in CI.

Results, findings and recommendations: `.ai/sessions/2026-12-17-claude-number-types-build/README.md`.
