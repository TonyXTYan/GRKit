# Number types for GRKit: built and benchmarked (17 Dec 2026)

Follow-up to `2026-12-17-claude-number-types` (the research write-up, on `claude/number-types-research-2026-12-17`).
Tony's answers to its six questions (17 Dec, 08:46–08:47 UTC): both paths (speed for games and rendering, accuracy
and precision for science); build them all and benchmark; keep exotic physics as compatible as possible; a global
time for games, a user-chosen time coordinate for science; cosmological expansion in scope; and the cap on
lensed-image orders user-configurable, "kind of like the rendering samples in blender".

What was built: crate `crates/grkit-prec` (see its README). Every type implements one trait, `Scalar`, and the two
benchmark problems are written once over it, so every type runs exactly the same sequence of operations.

- Benchmarks: `bench_x86-64_features.md` (Intel Xeon 2.3 GHz cloud VM, 4 cores, all features) and
  `bench_wasm32-wasip1.md` (the same pure-Rust benchmark compiled to `wasm32-wasip1`, run under Node 22).
  Timings are from one shared cloud machine; treat them as ratios, not absolute speeds.
- Checks: `checks/arrival_oracle.py` (independent mpmath oracle for the hard arrival cases, output in
  `checks/arrival_oracle.out`), `checks/kerr_orbit.py` (solves the reference Kerr orbit and its radial period).

## Results per type

Arrival = Schwarzschild radial light, "has it arrived by tick n?" (tick = 2^−20 M), 2000 easy cases and 100 hard
cases (five sets of 20) built to sit 6e-4 down to 4e-28 ticks from a tick. Kerr = a = 0.9, r ∈ [6, 10], 60° inclination, RK4 in
Mino time, h = 2^−7, 20 000 steps (57 radial periods); error is relative to a 512-bit run of the same steps.

| type | cost per op (add, mul, ln) | arrival: per case, wrong answers | Kerr: per step, relative error in r after 57 orbits | deterministic? |
|---|---|---|---|---|
| f32 | 0.4, 0.4, 4 ns | 20 ns; wrong on 6 of 2000 easy and 50 of 100 hard | 33 ns; 2e-4 | yes (tested) |
| f64 | 0.4, 0.4, 5 ns | 16–22 ns; wrong on 40 of the 80 hard cases within 5e-10 ticks (a coin toss) | 30 ns; 1e-13 | yes (tested) |
| dd (~106 bits) | 2.6, 2.6, 290 ns | 0.43 µs; wrong on 10 of the 20 cases at 4e-28 ticks | 1.7 µs; 4e-29 | yes (tested) |
| bigf128 / 256 / 512 | 16–60, 20–50 ns, 3.7–35 µs | 4.4 µs (128 bits); no wrong answers here, but no guarantee | 9 µs, 16 µs, 37 µs; 1e-33, 4e-72, reference | yes (tested) |
| iv64 (certified) | 2.5, 3.3, 22 ns | 0.11 µs; decides every case 6e-4 ticks from a tick, none at 5e-10 or closer ("undecided"), never wrong | certificate lost after 100 steps | yes (tested) |
| ball128 / 256 / 512 (certified, pure Rust) | 16–60, 20–50 ns, 3.9–35 µs | 4.5, 11, 39 µs; decides all 2100, never wrong | 10, 14, 28 µs; certificate lost after 350, 800, 1675 steps | yes (tested) |
| mpfr128 / 512 (certified, LGPL) | 50, 350–600 ns, 2.9–8.4 µs | 5.6, 13 µs; never wrong | 42, 78 µs; lost after 350, 1675 steps | not hashed |
| arb128 / 512 (certified, LGPL) | 20, 18 ns, 0.19–0.8 µs | 0.6, 1.3 µs; never wrong | lost after 350, 1675 steps | not hashed |
| escalation iv64 → ball128 → 256 → 512 → tie rule | – | 0.12 µs for the 2000 easy cases (all settled by iv64); 4.5–5 µs for hard ones (ball128); never wrong | – | yes (tested) |
| positions, 1e7 steps of 1e-3 from 1e20 | f64 2.1, cell 2.9, dd 6.1, fixed 7.4 ns per step | – | error: f64 1e4 (every step lost), cell 1.6e-6, dd 1.6e-6, 256-bit fixed point 0 | yes (tested) |

"Deterministic (tested)": a hash over every pure-Rust result (all arrival answers, final Kerr states at every
precision, position sums) is `d17d40a16605689b` on two native x86-64 runs, the build with MPFR and Arb linked, and
`wasm32-wasip1` under Node. ARM and Apple silicon are inferred to match (same IEEE operations, no fused
multiply-add, `libm` instead of the platform's maths), not tested. MPFR and Arb results were not hashed; their bits
may depend on the library version (inferred).

Correctness checks (tested): no certified type gave a wrong answer on any of 2100 arrival cases against a 512-bit
truth; an independent mpmath oracle (2000 bits, no Rust code) agrees on 12 hard cases from 1e-3 to 5e-30 ticks,
the last of which needed escalation to 256 bits. The pure-Rust ball and Arb agree to f64 on `ln 7`; on the Kerr orbit the ball, MPFR and Arb lose their
certificates at the same step count (checked every 25 steps), and in an earlier 1000-step run (not saved) the
ball's and Arb's radii agreed to the two printed digits at every tenth of the run.

## Findings

1. **Decisions: certified escalation costs about 7× an `f64` decision in the common case, and is never wrong.**
   Easy cases settle with the `f64` interval at 0.12 µs against 0.016 µs for plain `f64`; only near-ties pay for
   128-bit balls (4.5 µs pure Rust, 0.6 µs with Arb). Plain `f64` was wrong on every case closer than 5e-10 ticks
   and `f32` is unusable for decisions once tick counts pass 2^24. This is the GR form of SRKit's rule that exact
   predicates decide.
2. **Long integrations cannot be certified with intervals or balls.** All three certified libraries lose the
   certificate at the same step: radii grow about 23 % per RK4 step (the dependency, or "wrapping", effect), so
   each extra bit of precision buys only about 3.4 more steps (350 steps at 128 bits, 1675 at 512, under 5 orbits).
   Inferred route for certified orbits: closed-form Kerr geodesics in elliptic functions (Fujita and Hikida 2009;
   van de Meent 2020) evaluated in balls, where the error does not grow with time; validated ODE solvers (Lohner's
   method, Taylor models) are the other route. Neither is built.
3. **For science, the integrator, not the number type, limits accuracy.** The first integrals drift by 1.2e-6 for
   every type with at least 53 bits, the RK4 truncation at this step size, while `f64` rounding adds only 1e-13.
   Extra bits pay off only with a better integrator or a closed form.
4. **Positions: store integers.** At 1e20, `f64` drops every 1e-3 step; an i128 cell plus `f64` offset keeps them
   at 2.9 ns per step; 256-bit fixed point is exact at 7.4 ns per step and covers Planck length to 10^100
   light-years. This matches SRKit's integer grid.
5. **The pure-Rust ball is correct but its `ln` is slow**: 35 µs at 512 bits against 0.8 µs in Arb (eight square
   roots and a plain atanh series). Optimising it (table-based argument reduction, as Arb does) is known work.
6. **Determinism holds for every pure-Rust type, fast ones included**, across x86-64 and wasm: games can use
   `f32`/`f64` with `libm` and still replay identically; only the decisions need the certified path.

## Recommendation (inferred from the results; Tony to decide)

- Authoritative state: integers (fixed point or cells), as SRKit does.
- Decisions (arrival, causality, ordering): `decide::escalate`, pure Rust by default.
- Games and rendering: `f32`/`f64` with `libm`, on positions rebased to a cell.
- Science integrations: `f64` or `dd` with a better integrator for speed; for certified long-time results, closed
  forms evaluated in balls.
- MPFR and Arb: keep as optional native backends; the default stays pure Rust and MIT.
- Lensed-image orders: a user setting, like Blender's render samples, with a low default for games and higher
  for science (Tony, 17 Dec). Each extra order costs about 9 bits of precision (research notes).

## Open questions for Tony

1. Build closed-form Kerr geodesics (elliptic functions in balls) next, so orbits can be certified over any time?
2. Spend effort making the pure-Rust ball's `ln` fast, or accept Arb (LGPL, no web) for native science builds?
3. Keep `grkit-prec` as its own crate, or fold the winners into `grkit-num`?

## Related work merged meanwhile

`crates/grkit-arrival` (another session's prototype, merged into `claude/dev` on 17 Dec) decides Schwarzschild
arrival for general rays on SRKit's `Timestamp` clocks with its own private `f64` interval type, which its docs
say was kept apart while the number types were designed here. Its `Interval` and this crate's `Iv` do the same
job (outward rounding by one ulp); swapping in `grkit-prec`'s escalation would let it settle its `Undecided`
cases at 128–512 bits instead of stopping at a relative width of 1e-14. Not done; inferred to be a small change.
