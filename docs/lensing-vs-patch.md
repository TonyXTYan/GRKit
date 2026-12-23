# Exact light round a spherical mass, and where SRKit's gravity patch holds

17 Dec 2026. Built on `claude/lensing-2026-12-17`. Units: `m = GM/c²`; every length is in units of `m` and
every time is `c t`. Numbers below come from `cargo run --release -p grkit-match --example compare` (tables in
[`lensing-vs-patch/tables.md`](lensing-vs-patch/tables.md)) and the plot from `tools/plot_compare.py`.

## What was built

- **`grkit-num`**: Carlson `R_F` (duplication), Legendre `K` and `F`, adaptive Gauss-Kronrod (G7/K15),
  root finding on a bracket. Deterministic, `no_std`, pure-Rust `libm`.
- **`grkit-schwarzschild`**: exact Schwarzschild null geodesics (general relativity). With `u = 1/r`,
  `(du/dφ)² = 2m u³ − u² + 1/b²`. Periapsis and root gaps from a trigonometric form that stays well
  conditioned as `b → b_c = 3√3 m`; swept azimuth from periapsis in one Carlson `R_F` (closed form);
  deflection from infinity `2φ(∞) − π`, or, for `b > 20m`, from an integral with the `π` taken out analytically
  (no cancellation); coordinate time by quadrature after removing the turning-point singularity; captured legs
  (`b ≤ b_c`) with the cubic factored as `(b_c² − b²)/(b²b_c²) + 2m(u − 1/3m)²(u + 1/6m)`; images between two
  static points of any order (a root search on `b`, or on `ln(b/b_c − 1)` near the photon sphere); launches from a static observer with capture by a photon
  sphere or a surface of radius `R`.
- **`grkit-match`**: the patch (flat space, index `n_p = 1 + 2m/ρ`, as in the demo's `nullpath.js` and
  `lens.js`) with its rays in closed form, the demo's first-order (Born) bend, and the comparisons.

## Validation (all tested; 21 tests)

| check | what it pins | result |
|---|---|---|
| 40-digit oracle, 33 rows (`oracle/`) | deflection, sweep, time, captured legs, images; mpmath quadrature from the geodesic equations, Darwin's closed form inside the script | ≤ 2e-15 relative (near `b_c`: ≤ 4e-16/δ) |
| Darwin (1959) in Legendre `K`, `F` | the reduction and roots, `b = 5.25…50` | ≤ 1e-15 |
| weak field `4ε + (15π/4)ε² + (128/3)ε³ + (3465π/64)ε⁴ + (3584/5)ε⁵ + (255255π/256)ε⁶` | `b = 300…1e10` | remainder `< 2e4 ε⁷` |
| strong deflection (Bozza 2002) `−ln δ + ln[216(7 − 4√3)] − π` | log divergence at `b_c`, `δ = 1e-3…1e-8` | remainder `O(δ ln δ)` |
| `r_p − 3m ≈ m√(6δ)` | periapsis near the photon sphere | to `O(√δ)` |
| Weinberg first-order time | `c t` to `O(m)`; remainder shrinks 100× for 10× smaller `m` | yes |
| radial `c t = Δr + 2m ln((r₂ − 2m)/(r₁ − 2m))` | time of `b = 0` rays | ≤ 2e-15 |
| capture `b < max(b_c, R/√(1 − 2m/R))` | launches from `1e8 m` at `±1e-9` of the edge, `R = 0…1000` | exact |
| image ray sweeps its target; swept azimuth monotone in `b` on both branches | the premise of the root search | yes |
| SRKit `srkit-gr`: `deflection_angle`, `shapiro_delay_between` (Sun, SI) | first order agrees; exact − SRKit equals the second-order term `(m²R/r_e r_r)[(15/4)θ/sin θ − 4/(1 + cos θ)]` (Teyssandier & Le Poncin-Lafitte 2008) | remainder at rounding (`1e-4` m of `3e11` m) |
| patch closed forms vs quadrature; patch series `4ε + 2πε² + (32/3)ε³` | the patch's own rays | ≤ 4e-15 |
| patch with GR's isotropic index `(1 + m/2ρ)³/(1 − m/2ρ)` | Fermat rays in flat isotropic space reproduce GR's sweep and time | 1e-8 (quadrature limit) |

Inferred, not tested: that the patch's radius is best matched to the isotropic radius (argued below; the
"areal" column of table B shows the alternative is worse for `R ≳ 4m`); Kerr as the next step.

## Matching the patch to Schwarzschild

In isotropic coordinates Schwarzschild space is conformally flat, so light obeys Fermat's principle in flat
space with `n(ρ) = (1 + m/2ρ)³/(1 − m/2ρ) = 1 + 2m/ρ + (7/4)m²/ρ² + …`. The patch keeps the first term. So:
the patch's `ρ` is the isotropic radius (`r = ρ(1 + m/2ρ)²`), its time is Schwarzschild `t`, the impact
parameter `b = nρ sin ψ` is the same invariant `L/E` in both, and a static observer's measured angles are the
isotropic coordinate angles. Comparisons are at equal `b` (bends), equal isotropic endpoints (delays), equal
isotropic surface radius (capture) and equal isotropic observer radius and viewing angle (near field).

The second-order gap is then exact: GR bends by `4ε + (15π/4)ε²`, the patch by `4ε + 2πε²`; the missing
`(7π/4)ε²` is the `π B/b²` from the `(7/4)m²/ρ²` term of the index.

## Where the patch holds

![relative error of the bend and of the Einstein ring](lensing-vs-patch/error.png)

| quantity | patch traced (demo `lensMarch`, `nullPath`) | first-order Born (demo `lensBorn`, `4m/b`) |
|---|---|---|
| bend from infinity within 1% | `b > 140m` | `b > 295m` |
| bend within 10% | `b > 16.6m` | `b > 30m` |
| bend at `b = 10m` (grazing a body of radius ~9m) | −19% | −32% |
| bend at `b = 6m` (near the photon sphere) | −47% | −61% |
| Einstein ring seen from `ρ_o`, within 1% | `ρ_o > 1200m` | `ρ_o > 5200m` |
| Einstein ring from `ρ_o = 20m` | −8.5% | −12% |
| capture threshold, body of areal radius 10m | −1.9% | n/a |
| capture threshold, `R ≤ 3m` (compact, or a hole) | −26% to −52%: no photon sphere | n/a |
| delay between fixed points | ≤ 0.1% once `b ≳ 30m`, 2–10% inside `b ~ 10m` | chord formula: see below |

Short version: the patch is a good weak-field model, `O(m/b)` relative error, and twice as good as the
first-order bend at the same `b`. It is not a strong-field model: below `b ≈ 15m` it is off by more than 10%,
it has no photon sphere (it bends without limit only as `b → 2m`), and for any body more compact than `3m`
its capture threshold is a quarter to a half too small. A hole's dark disc comes out at half GR's size.

**The chord delay formula is a separate, larger problem.** `4m artanh(R/(ρ_e + ρ_r))` on the straight chord
(SRKit's `shapiro_delay_between`, the demo's `shapiroLen`) is first order *and* evaluated on the wrong path. Its
error is the "enhanced" second-order term `≈ −2m²R/b_s²` (chord length `R`, chord impact parameter `b_s`), which
grows with path length: past `4mR/b_s² ~ 1` the straight chord passes noticeably closer to the body than the
bent ray does, and the formula is off by percents (table C: +2.2% at `b = 1000m`, `ρ = 10⁵m`; +14% at
`b = 100m`, `ρ = 3000m`). Tracing the patch ray instead stays within 0.1% there. At the game's lens star B
(`m = 1 m`) that crossover is a path of a few tens of metres past the limb.

## Recommendations

1. **For strong lensing in the demo, use the exact index rather than GRKit rays.** Replacing `1 + 2r_g/r` by
   `(1 + h)³/(1 − h)`, `h = r_g/2ρ` (and its gradient) in `nullpath.js` and the remap's march makes the existing
   Fermat tracer exact GR for static observers: photon sphere, capture at `b_c`, rings, delays, all of it,
   with `ρ` read as the isotropic radius. The gradient is `dn/dρ = −(h/ρ) n [3/(1 + h) + 1/(1 − h)]`. The
   integrals are tested here (last row of the validation table); the JS change itself is not written or tested.
   It is one function per renderer; it turns the patch into general relativity for light, so it should be
   labelled as such. The index diverges at the horizon `ρ = m/2`, so rays stop at the surface, or just
   outside the horizon for a hole.
2. Keep the patch's index where its error is acceptable: rays with `b > 150m` (1%) or `> 17m` (10%).
3. Stop using the chord Shapiro formula for long grazing paths (`4mR/b_s² ≳ 0.2`); use the traced ray's time.
4. If the demo or the game needs a body with `R < 3m` (the demo's star C, `R = 2.67m`), only the exact
   index or GRKit gives it a photon sphere; the patch gives the wrong capture edge by a third.
5. Next in GRKit: Kerr (Boyer-Lindquist; null geodesics reduce to Carlson integrals too, Gralla & Lupsasca
   2020). Spin breaks the conformal-flatness trick, so the index route stops working there.
   (Done since, 17 Dec 2026: `grkit-metric` and the Kerr camera in `grkit-render`.)
