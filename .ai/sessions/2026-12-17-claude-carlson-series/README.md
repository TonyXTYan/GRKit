# Carlson integrals by duplication plus a bounded series (17 Dec 2026)

Tony, 17 Dec 2026, answering "Should I speed up the certified integrals next?": "Speed it up".

Branch `claude/carlson-series-2026-12-17` off `claude/dev` (be1658d). Change: `crates/grkit-prec/src/ell.rs`
(`rf`, `rj`, and through them `rd`, `K`, `E`, `Π`).

## Before

Duplication until the arguments agreed to the working precision, then a monotone enclosure (`R_F ∈ H^(−1/2)` over
the hull `H`). Each step shrinks the spread by 4, so it took about `bits/2` steps, and every `R_J` step also costs
an `R_C`. That was most of the 35 ms per 512-bit orbit evaluation.

## After (derived, then tested)

A few duplication steps, then the Dirichlet-average series (Carlson 1977, *Special Functions of Applied
Mathematics*, ch. 5–6; DLMF 19.19). With any exact `A > 0` and `X_i = 1 − x_i/A`:

- `R_F = A^(−1/2) Σ_N T_N/(2N+1)`, weights `b = (½, ½, ½)`;
- `R_J = A^(−3/2) Σ_N 3T_N/(2N+3)`, weights `b = (½, ½, ½, 1)`;
- `Σ_N T_N t^N = Π (1 − X_i t)^(−b_i)`, so `N T_N = Σ_{k=1..N} s_k T_(N−k)`, `s_k = Σ b_i X_i^k` (any degree, no
  table of coefficients to copy).

Tail bound. `T_N` is a sum of degree-`N` monomials with positive coefficients that sum to `(c)_N/N!`
(`c = Σ b_i`), so `|T_N| ≤ ε^N (c)_N/N!`, `ε = max |X_i|`. Then

- `R_F`: `|T_N/(2N+1)| ≤ ε^N (1/2)_N/N! ≤ ε^N`, tail after `K` `≤ ε^(K+1)/(1 − ε) ≤ 2ε^(K+1)`;
- `R_J`: `|3T_N/(2N+3)| ≤ ε^N (3/2)_N/N! ≤ (N+1)ε^N`, tail `≤ 2(K+2)ε^(K+1)`;

both for `ε ≤ 1/4`. `A` is the exact midpoint of the weighted mean, so each `X_i` ball holds its true value and the
result is certified. Duplication stops at `ε ≈ 2^−t`, `t = (2·bits²/C)^(1/3)` (balancing `t/2` steps of cost `C`
against the `K²/2` multiplications of a degree-`K = bits/t` series), with `C` = 12 for `R_F`, 60 for `R_J`. The
timings were flat (within 15%) for `C` from 6 to 40 and 30 to 200, so the choice is not delicate (tested).

## Checks

| check | result |
|---|---|
| `checks/series.py` (mpmath, 80 digits): both series and both tail bounds at 4 argument sets × 3 step counts × `K` = 4, 8, 16, 24, and `\|T_N\| ≤ ε^N (c)_N/N!` at every `N` | all inside; worst error is 1.3% of its bound |
| New test `carlson_series_contains_mpmath_values`: 5 cases (a zero argument, `2^−20`, `p` far off) at 128, 256, 512 bits against 120-digit `elliprf`/`elliprj` | all contain the reference; > 110, 230, 470 bits |
| Mutation: halve `K` and drop the tail term | that test fails (misses by 8e−30 at 128 bits); halving `K` alone keeps containment but fails the bits check |
| All earlier tests (independent ODE oracle at 512 bits, 10^6 and 10^20 periods, RK4, reference values) | pass unchanged |
| Bits after `n` radial periods (the table in the Kerr write-up) | identical at every width and every `n` to 10^30 |
| Determinism hash | `27aae1fe4a703b06` on x86-64 native and wasm32-wasip1 (Node 22). It differs from yesterday's `19d2c91db46552f4` because the last bits of each value differ (new algorithm), not because platforms differ |

## Timing (one evaluation of r, z, t, φ; Intel Xeon 2.3 GHz VM; wasm32-wasip1 under Node 22)

| type | before | after | speed-up | wasm before | wasm after |
|---|---|---|---|---|---|
| f64 | 17 µs | 4.9 µs | 3.5× | 59 µs | 8.1 µs |
| ball128 | 1.41 ms | 0.36 ms | 3.9× | 4.3 ms | 0.97 ms |
| ball256 | 5.8 ms | 0.93 ms | 6.2× | not run | 2.7 ms |
| ball512 | 35 ms | 3.45 ms | 10× | not run | 9.8 ms |

Build (roots and complete integrals): ball512 49 ms → 6.2 ms, ball128 2.2 → 0.83 ms. Single runs on a shared VM;
treat as ±15%.

## Not done (inferred)

- What is left is probably `sn` (theta series, plus `sin`/`cos`) and the `R_C` calls in the first `R_J` steps; not
  profiled.
- `sn` as `m → 1` is still untested (the theta series slows).
