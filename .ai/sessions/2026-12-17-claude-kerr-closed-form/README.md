# Closed-form Kerr orbits in certified balls (17 Dec 2026)

Tony, 17 Dec 2026 (answering "Should I build closed-form Kerr orbits in certified balls next?"): "Build it".

Branch `claude/kerr-closed-form-2026-12-17` off `claude/dev` (2ea6b65). Code in `crates/grkit-prec`:
`real.rs` (the `Real` trait: `f64` and ball `sin`, `cos`, `exp`, `atan`, `π`, hulls), `ell.rs` (Carlson
`R_F`, `R_J`, `R_D`, `R_C`, Jacobi `sn`, incomplete `E` and `Π`), `kerr_cf.rs` (the orbit), `examples/kerr_cf.rs`.

## Why

Step-by-step integration (the number-types build, same day) loses its certificate within about 5 radial orbits at
any width: each RK4 step multiplies the ball radius by about 1.23, so more bits only delay the loss. A closed form
does not step. Whole periods are counted exactly (an integer times a complete integral) and only the remainder is
evaluated, so the radius grows linearly with time.

## What it computes

Bound Kerr geodesic with constants `E < 1`, `L`, `Q ≥ 0`, spin `a`, Boyer–Lindquist coordinates, `z = cos θ`,
Mino time `λ`, starting at pericentre on the equator moving to `z > 0`, `t = φ = 0` (Fujita & Hikida 2009, CQG
26 135002; formulas in the doc comment of `kerr_cf.rs`):

- `r(λ) = r₃ + (r₂ − r₃)/(1 − h sn²(κλ | m_r))` and `z(λ) = z₋ sn(√(β) z₊ λ | z₋²/z₊²)`;
- `t(λ)`, `φ(λ)` from the partial fractions of the Mino-time equations, integrated with `u`, `E(u)`, `Π(n; u)` and
  `∫du/(1 − n sn²)²`.

How each piece is made certified:

- **Roots** of the radial quartic: Newton on exact midpoints, then a proven sign change across `[x − δ, x + δ]`.
- **Carlson integrals**: duplication until the arguments agree, then the remaining integral is enclosed by
  monotonicity (`R_F` and `R_J` decrease in each argument), with no series and so no truncation bound to trust.
- **`sn`**: ratio of theta series in the nome `q = exp(−πK'/K)`, each cut with a bounded geometric tail.
- **`sin`, `cos`, `exp`, `atan`**: Taylor series with alternating or geometric remainder bounds; `π` by Machin.
- **Remainder of a period**: evaluated at an exact point `p` proven inside `[−K, K]`; the distance to the true
  phase times a bound on the integrand (ball arithmetic over the whole radial range) is added to the radius.

## Checks (all tested, in `cargo test -p grkit-prec`)

| check | result |
|---|---|
| Formulas against a 40-digit mpmath ODE integration (`checks/derive.py`) | r, z, t, φ agree to 2e−38 at 4 times (absolute) |
| `∫du/(1 − n sn²)²` (my first form had `n³` where `n²` belongs; re-derived symbolically in `checks/derive_v2.py`) | agrees with 40-digit quadrature to 6e−40 (`checks/derive.py`) |
| 512-bit ball against an independent 60-digit ODE oracle (no elliptic functions, `checks/oracle.py`) at λ = 0.7, 2, 4.1, 6.3, 9.9 | oracle inside every ball (within its own 2^−150); radius < 1e−130 |
| 128-bit ball holds the 512-bit midpoint | yes, all 20 values |
| f64 closed form against f64 RK4 (step 2^−7), 8 Mino times | within 1e−7 relative (RK4's own truncation) |
| After 10^6 and 10^20 radial periods | `r` ball contains the pericentre `r₂`; radius < 1e−100; `t` keeps > 380 bits |
| Determinism hash (ball256 and f64 values) | `19d2c91db46552f4` on x86-64 native and on wasm32-wasip1 (Node 22) |

The oracle check caught one real bug before it shipped: `z` needs `(−1)^j` after reducing the phase by `j` half
periods (`sn(u + 2K) = −sn u`); the f64 and ball paths agreed with each other because both share the code.

## Results (Intel Xeon 2.3 GHz VM; one evaluation on wasm32-wasip1 under Node 22 in brackets)

| type | build (roots, complete integrals) | one evaluation of r, z, t, φ |
|---|---|---|
| f64 | 0.15–0.23 ms | 17 µs (59) |
| ball128 | 2.2 ms | 1.4 ms (4.3 ms) |
| ball256 | 8.0 ms | 5.7 ms |
| ball512 | 49–51 ms | 35–36 ms |

Orbit: `a = 0.9`, pericentre 6, apocentre 10, `z_max = 0.5`. Radial Mino period 2.721759519192091; coordinate time
per radial period 208.656831224 M. Bits of relative accuracy at `λ = nΛ_r + 0.3`:

| radial periods n | t (M) | ball128 r, t | ball256 r, t | ball512 r, t | f64 closed form: error in r, relative error in t |
|---|---|---|---|---|---|
| 1 | 2.2e2 | 106, 100 | 234, 228 | 490, 484 | 2.7e−15, 2.5e−16 |
| 10^3 | 2.1e5 | 97, 100 | 225, 228 | 481, 484 | 5.5e−13, 2.8e−16 |
| 10^6 | 2.1e8 | 87, 100 | 215, 228 | 471, 484 | 3.6e−10, 1.4e−16 |
| 10^9 | 2.1e11 | 77, 100 | 205, 228 | 461, 484 | 1.1e−7, 2.9e−16 |
| 10^12 | 2.1e14 | 67, 100 | 195, 228 | 451, 484 | 8.8e−5, 1.5e−16 |
| 10^15 | 2.1e17 | 57, 100 | 185, 228 | 441, 484 | 0.27, 1.5e−16 |
| 10^20 | 2.1e22 | 40, 100 | 168, 228 | 424, 484 | 0.27, 2.0e−16 |
| 10^25 | 2.1e27 | 24, 100 | 152, 228 | 408, 484 | 0.27, 1.3e−16 |
| 10^30 | 2.1e32 | 7, 100 | 135, 228 | 391, 484 | 0.27, 3.5e−16 |

Reading it:

- `r` loses log2(10) ≈ 3.3 bits per decade of orbits at every width: linear radius growth, as the construction says.
  `t` keeps its relative bits because `t` itself grows linearly.
- 10^30 orbits of this orbit is 2.1e32 M. For a 10 solar-mass hole (`M = 4.93e−5 s`) that is 1.0e28 s, about
  2e10 times the age of the universe (inferred unit conversion). At that point the 512-bit ball still gives `r` to
  391 bits (about 1e−117 relative; 1e−112 m at `r ≈ 1.5e5 m`, far below the Planck length).
- The f64 closed form does not drift in the mean (t stays at 1e−16 relative), but its phase error grows as
  `n·2^−53`, so by 10^15 orbits it no longer knows where on the orbit the body is (error 0.27 in r is the full
  phase being wrong, not noise).
- Versus RK4 (number-types build): certified RK4 lost its certificate after 350 (128-bit), 800 (256-bit) and 1675
  (512-bit) steps, under 5 orbits (`../2026-12-17-claude-number-types-build/README.md`).

## Limits (inferred, not tested)

- Cost: the Carlson integrals use plain duplication with a monotone enclosure, about `bits/2` steps. Carlson's
  Taylor series with a proven remainder bound should cut that several-fold; not done. (Done the same evening:
  `../2026-12-17-claude-carlson-series/README.md`, 3.5–10 times faster; that changes the hash below.)
- `sn` from theta series slows as `m → 1` (high eccentricity, `q → 1`); tested only at `m_r ≈ 0.37`-like values
  (this orbit). A Landen or imaginary-modulus transform would fix it.
- Only bound, non-plunging orbits with real distinct radial roots. The `a = 0` and `Q = 0` branches are written but
  not tested. The orbit's `r0` field is ignored: the orbit starts at the true pericentre `r₂`, which differs from
  6.0 by 7e−15 because the constants are rounded to f64.
- The constants `E, L, Q` are taken as exact binary numbers. Uncertainty in them is not propagated (it could be,
  by passing balls in place of `f64`).

## Open questions for Tony (recommend, don't settle)

1. Speed up the Carlson integrals (series with proven bounds) before using this in anything interactive? I'd say
   yes for science runs; games only need `r` and `z`, which skip the integrals.
2. Add an `r, z`-only fast path for rendering (no `t`, `φ`)? Cheap, and the phase never drifts.
3. Use the closed form as the certified oracle for GRKit's RK4 / symplectic integrators (test their long-time
   error against a ball)?
