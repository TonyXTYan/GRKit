# grkit-metric

Exact metrics of stationary spacetimes, their curvature, and their geodesics. `no_std`, `libm` only, deterministic.

The metrics, inverse, connection, curvature, geodesic equations and invariants also run in wide number types, certified
or not, through `grkit-prec` (see [its README](../grkit-prec/README.md), "Curved spacetime in wide types").

## Conventions

- Geometrised units, G = c = 1. Mass M, spin a = J/M and charge Q are lengths; Λ is a length⁻². Scale to SI outside the crate: SRKit's `systems::UnitSystem` does it, and keeps G's error out of a mass given as GM.
- Signature (−, +, +, +), Riemann and Ricci as in Misner, Thorne & Wheeler; `conventions` gives the factor for any other choice. Coordinates are named by each metric (`Metric::COORDS`, `Metric::CHART`).
- Geodesics are Hamilton's equations for H = ½ g^{μν} p_μ p_ν with covariant momenta, so H = −μ²/2 (μ² = 1 timelike, 0 null). For timelike orbits λ is proper time; E = −p_t, L_z = p_φ.
- Impact parameter b = L_z/E, positive for light moving with the hole's rotation (prograde).
- Carter's constant 𝒬 = p_θ² + cos²θ (a²(μ² − E²) + L_z²/sin²θ), so 𝒬 = 0 in the equatorial plane.

## What is in it

| Item | Where |
|---|---|
| Shared interface: write g once, generic over the scalar; inverse, ∂g, Γ, Riemann, Ricci, Kretschmann, geodesic RHS follow with exact (forward-mode dual) derivatives | `metric`, `real` |
| Dormand–Prince 5(4) integrator in `f64`; DOP853 8(5,3) in `f64` for long orbits at small tolerances (`integrate_high_order`); Gragg–Bulirsch–Stoer extrapolation (order up to 48) in any scalar with no enclosure. All with events, landing exactly on the end parameter | `ode` |
| Geodesic tracing with mass-shell and invariant drift (`trace`, and `trace_high_order` for long orbits); exact equatorial deflection | `geodesic` |
| Circular equatorial orbits for any stationary axisymmetric metric: Ω, E, L, photon orbit, ISCO, static photon sphere, critical impact parameter | `circular` |
| Kerr–Newman in Boyer–Lindquist (Kerr is Q = 0): horizons, ergosurface, BPT photon orbit and ISCO, Carter's 𝒬, Mino-time separated equations, spherical photon orbits, Bardeen shadow curve | `kerr_newman` |
| Kerr–Newman in Cartesian Kerr–Schild (regular through the future horizon) and the map from Boyer–Lindquist | `kerr_schild` |
| Static spherical metrics from A, B, C: Reissner–Nordström, Kottler (Schwarzschild–de Sitter), Ellis–Bronnikov wormhole | `spherical` |
| Holes with measured mass, spin and charge; the metric, curvature and geodesics at an uncertain point; Monte Carlo ([docs/measured.md](../../docs/measured.md)) | `measured` |
| The three free signs, and what each tensor becomes in another text's choice | `conventions` |

Schwarzschild is `KerrNewman::kerr(m, 0.0)`, `ReissnerNordstrom::new(m, 0.0)` or `Kottler::new(m, 0.0)`; the tests check these give identical components.

## Writing a metric that stays certified

`components<T: Real>` is called with `f64`, dual numbers and, from `grkit-prec`, balls that must enclose the truth. So:

- pass `T::cst` only a stored parameter or a literal; form a², Λ/3 and the like in `T::Base` and `T::lift` them
  (in `f64` this is the same arithmetic, bit for bit);
- never branch on `val()`, which is a ball's midpoint; ask `at_least` or `is_zero`, which say only what is proven;
- take π/2 from `T::half_pi()`.

A metric that breaks these (the binary metric in `grkit-methods` looks up tables by `val()`) is fine in `f64` and `BigF`
but its balls prove nothing.

## Tested

51 tests and 2 examples in the documentation (`cargo test -p grkit-metric --release`, under a second; debug builds are much slower). The oracle is `oracle/oracle.csv`, made by `oracle/oracle.py` (mpmath at 40 digits, sympy for the polynomials).

| Claim | Check |
|---|---|
| long orbits by `ode::integrate_high_order` | its order conditions and measured order; four bound Kerr orbits over 200 radial periods against the closed form, and one in Kottler's metric against a 128-bit run (`tests/high_order.rs`, `grkit-prec/tests/long_orbits.rs`) |
| `f64` results are unchanged by the wide types | hashes of every tensor, invariant, orbit finder and integrator over about 1,900 metric–point pairs, taken before the change (`tests/f64_bits.rs`) |
| Field equations | Kerr Ricci-flat (BL and KS); Kerr and RN Kretschmann closed forms; Kerr–Newman Ricci = electrovacuum stress from A = −(Qr/Σ)(dt − a sin²θ dφ); Kottler R_μν = Λg_μν; Ellis R_ll = −2b₀²/(l² + b₀²)² (null energy violated) |
| Charts | KS det g = −1; Jᵀ g_KS J = g_BL; closed-form inverses equal cofactor inverses |
| Kerr photon orbits, ISCO, circular E | generic finder vs Bardeen–Press–Teukolsky to 1e-12 for a ∈ {0, 0.3, 0.7, 0.9, 0.998}, both senses; vs 40-digit oracle |
| Kerr light deflection | 21 rows (a up to 0.99, b = ±8, ±20, ±100) vs quadrature to 2e-11 |
| Schwarzschild cross-check | a = 0 vs the lensing crate's independent oracle (`oracle/oracle.csv`), b from 5.3 M to 1000 M |
| Kerr weak-field series | through third order in M/b, both senses, at b = 1000 M, to 1e-9 |
| Capture threshold | rays at b_c(1 ∓ 1e-6) of the equatorial photon orbit are captured / escape after winding |
| Shadow edge | Bardeen's curve at a = 0.9, θ_o = 90° and ≈57°: rays 0.2 % inside are captured, 0.2 % outside escape; a → 0 gives a circle of radius 3√3 M |
| E, L_z, 𝒬, mass shell | inclined eccentric Kerr orbit for ~25 radial periods: 𝒬 drift < 1e-10, shell < 1e-11; turning points equal the roots of R(r) and Θ(θ) |
| Mino time | radial period vs quadrature (1e-9 relative); Hamiltonian and Mino integrations agree on r, θ, φ at equal t |
| Horizon crossing | Kerr–Schild: proper time to r = 3 equals Boyer–Lindquist's to 1e-9; shell and L_z hold through r₊ |
| Reissner–Nordström | horizons; photon sphere closed form; ISCO quartic (sympy) and oracle; 6 deflection rows; weak-field series through third order |
| Kerr–Newman | horizons, ergosurface, photon-orbit residual r² − 3Mr + 2Q² ± 2a√(Mr − Q²) at the found root; ISCO vs oracle; 6 deflection rows; 𝒬 conserved |
| Kottler | both horizons; photon sphere 3M for all Λ; static radius (3M/Λ)^⅓; ISCO quartic (sympy) and oracle; stable orbits vanish at ΛM² = 36/15⁴; light orbits identical to Schwarzschild's |
| Ellis wormhole | α = 2K(b₀/b) − π (derived in the source) vs quadrature to 1e-25 and integration to 1e-11; throat is the photon sphere; b < b₀ passes through, b > b₀ turns at √(b² − b₀²) |
| Spreads | r₊ and ISCO slopes by hand and in SymPy; curvature and a 150 M Kerr orbit with an uncertain start against displaced `f64` runs; near a horizon, near χ = 1 and near the critical ray the flag comes up and the Monte Carlo counts the draws with no answer (`tests/measured.rs`, `oracle/cas` `MEA-1`) |
| Signs | the whole curvature code run on −g for four metrics; Einstein's equation for a charge's field in all eight conventions; SymPy on Kerr–Newman (`CNV-1`) |

## Inferred, not tested

- The deflection residual beyond the starting radius is O(M|b|/r_far²); the tests start at 1e8 M, so it is below the tolerance, but its form is from the weak-field integrand, not checked separately.
- Shadow checks are pointwise (11 points per inclination, 0.2 % offsets); the curve between them is assumed.
- Nothing inside r₋ is tested in this crate. `grkit-bridges` does: in ingoing Kerr–Schild coordinates a falling body with P = E(r² + a²) − aL_z > 0 at r₋ crosses it, turns inside, and the coordinates end for it when it comes back out to r₋; with P < 0 they end on the way in.
- Integration accuracy for orbits much longer than tested (200 radial periods here, 1,000 in `bench/numerics`) is not measured.
