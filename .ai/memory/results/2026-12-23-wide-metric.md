# Wide number types in grkit-metric

Date: 23 Dec 2026. Status: built and tested on `claude/wide-metric-2026-12-23`, merged into `claude/dev` the same day; Tony asked for it ("build the wide precision support"), the design choices below are Claude's and await him.

One line: the metric, inverse, connection, curvature and geodesic code runs on `Ball` (certified) and `BigF` (not) at 128 to 1024 bits as well as `f64`, whose bits are unchanged.

## Design

- **The bridge.** `grkit-prec` depends on `grkit-metric` and implements its `Real` for `Ball<W>` and `BigF<W>` (`src/metric.rs`). Coherence allows the impl only in one of the two crates, and this way `grkit-metric` stays `no_std` and free of big integers. Merging the two traits was rejected: by-value operators keep the `f64` formulae readable and free, by-reference methods are needed for MPFR and Arb.
- **What `Real` gained**, one item for each way a ball can lie: `Base` and `lift` (constants such as a² and Λ/3 are formed in the base type, since the `f64`-rounded value is a different number), `half_pi`, `at_least` (a proven comparison) and `is_zero` (exactly zero, error bound included). All are required methods, so a new scalar must face them.
- **`Ball` is now `Copy`** (it was already plain data).
- **Integrators exclude balls by type** (`Approximate`): a stepped ball would cover rounding and not truncation, and look certified. Integration in wide types is Gragg–Bulirsch–Stoer extrapolation, because the step of a fixed order p shrinks as tol^(1/p).
- **1024 bits** needed π and ln 2 beyond the 512-bit cached values; narrower balls keep the old constants, so their bits do not change.

## Tested

- `f64`: hashes over about 1,900 metric–point pairs and several orbits, taken on 4479c85, unchanged. Speed no worse; Boyer–Lindquist calls a little faster (sin and cos now shared).
- Balls at 128, 256, 512 and 1024 bits enclose every component of g, g⁻¹, Γ, Riemann and K from `oracle/wide_metric_ref.py`, near-horizon (r₊ + 2^−100) and a = 1 − 2^−50 included; Ricci balls hold 0 (Kerr, both charts) and Λg (Kottler).
- Stepped `BigF<8>`: principal rays against logarithms to 1e-20 or better at r₊ + 2^−60; a Kerr–Newman orbit through apocentre against quadratures to 1e-38; Hamilton's and Mino's equations against the certified `kerr_cf` to 1e-36.

## Inferred, not tested

- That the chain rule on dual numbers over balls encloses derivatives for every metric follows by inclusion; it was sampled at one region and at the reference points, not proved in Lean.
- 1024-bit stepping was not run: at tolerance 1e-290 the order cap of 48 makes it very slow.

## Finding

In Boyer–Lindquist coordinates the `f64` Kretschmann scalar is 4 % off at r₊ + 6e-8 M and wrong by 10⁵ at r₊ + 2e-10 M (a = 0.9). It is the chart: the components carry powers of 1/Δ that cancel in K. Kerr–Schild keeps the digits.
