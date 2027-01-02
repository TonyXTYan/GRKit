# Exact, approximate and data methods in GRKit

Date: 21 Dec 2026. Crate: `grkit-methods`. Measurements: `cargo run --release -p grkit-methods --example measure`
(tables below are its output); tests: `cargo test --release -p grkit-methods`.

Units are geometrised (G = c = 1); M is a hole's mass, b an impact parameter, d a separation, all lengths.

## 1. The interface

Every method carries a tag (`MethodInfo`): an id, a name, its **kind** (exact, approximate, data), the model and
coordinates, how it is **evaluated** (closed form, quadrature, integration, table), its **domain** in words, its
leading **error** in words, a reference and its parameters. At a given input, `validity(…)` answers `Inside` with a
predicted signed relative error, or `Outside` with a reason. Observables are traits on top (`Deflection`,
`EinsteinRing`); an exact metric is used through `grkit_metric::Metric` as before.

- **Exact** means an exact solution of Einstein's equations; its only error is the evaluation's.
- **Approximate** means not a solution; its domain is set by a tolerance on its predicted error, and the tests
  measure its error against an exact method inside that domain. A domain that is only asserted is not accepted.
- **Data** is for values computed elsewhere: the SXS runs (section 6), with their DOI and licence in the tag.

The tag is plain data with a JSON form. `grkit-render` writes it under `"method"` in every meta file (`fan`,
`orbit`, `sling`, and a new `<out>.json` beside a `kerr` frame), so a picture says whether it is exact GR or the SR
gravity patch.

What is registered now:

| id | kind | evaluation | domain (tol = 1%) |
|---|---|---|---|
| `schwarzschild` | exact | closed form (Carlson R_F) | b > 3√3 M |
| `kerr` | exact | integration (DP5, rtol 1e-13) | \|b\| above the photon orbit's b_c for its sense; q = 0 |
| `schwarzschild-ring` | exact | closed form + root search | observer outside r = 3M |
| `born` | approximate | closed form, 4M/\|b\| | \|b\| ≥ b_min: 296 M (a = 0), 196 M to 396 M (a = 0.998, prograde to retrograde) |
| `sr-patch` | approximate | closed form | non-rotating, b ≥ 141 M |
| `thin-lens-ring` | approximate | closed form, √(4M/ρ_o) | ρ_o ≥ 5422 M |
| `superposed-kerr-schild` | approximate | integration | separation ≥ 10 M_total |
| `imr-phenom-d` | approximate | closed form in frequency, Fourier transform to time | mass ratio ≤ 18, \|χ\| ≤ 0.85, aligned spins, circular; (2, ±2) only |
| `coalescence` | approximate | integration | as `imr-phenom-d`; its metric a fair approximation at d ≥ 10 M and exact from 30 M after the peak |
| `sxs` | data | table | the run's own span; SXS:BBH:0180, SXS:BBH:0305 |
| `kerr-camera`, `schwarzschild-isotropic-fermat` | exact | renderer tags | as the renderers |

## 2. Born bend, `4M/|b|`

**Derivation of the predicted error.** The exact equatorial Kerr bend has the weak-field series, in $x=M/|b|$,
$\hat a=a/M$, $s=+1$ prograde,

```math
\alpha=4x+(15\pi/4-4s\hat a)x^2+(128/3-10\pi s\hat a+4\hat a^2)x^3+O(x^4),
```

checked against integrated Kerr rays at b = 1000 M to 1e-9 (`grkit-metric`, `kerr_weak_field_series`). Born keeps
the first term, so its relative error is $4x/\alpha-1\approx-(15\pi/16-s\hat a)x$: about −2.95 M/b for Schwarzschild. The
predicted error uses the full third-order α. The domain is $|\mathrm{predicted}|\cdot(1+x)\le\mathrm{tol}$; the factor covers the
fourth-order term (measured $|\mathrm{measured}-\mathrm{predicted}|\approx0.1x|\mathrm{predicted}|$ at the edge).

"b > M" is not a usable domain: at b = 20 M Born is already about 15% low, and below b_c = 3√3 M the exact ray is captured.

**Measured** against integrated Kerr, tol 1%, a selection:

| a/M | sense | b/M | measured | predicted | inside |
|---|---|---|---|---|---|
| 0 | either | 148 | −1.998e-2 | −1.997e-2 | no |
| 0 | either | 296 | −1.000e-2 | −1.000e-2 | yes |
| 0.5 | retro | 346 | −1.000e-2 | −1.000e-2 | yes |
| 0.998 | pro | 391 | −4.975e-3 | −4.975e-3 | yes |
| 0.998 | retro | 3963 | −9.954e-4 | −9.954e-4 | yes |

Tested: four spins × both senses × b at 1, 1.5, 3, 10 × b_min: measured within 1%, within `0.2 x |predicted|` of the
prediction; 0.9 b_min is outside.

## 3. SRKit's gravity patch (not general relativity)

The patch's bend from `grkit-match` has the series $4x+2\pi x^2+(32/3)x^3$, so against exact Schwarzschild its
relative error is $\approx-(7\pi/16)x\approx-1.37 M/b$ (it misses $(7\pi/4)x^2$ of the bend). Domain at tol 1%: b ≥ 141 M.
Measured: −9.94e-3 at b = 141 M (predicted −9.93e-3); tested as Born. It has no spin, so it stands in for
Schwarzschild only.

## 4. Thin-lens Einstein ring, `√(4M/ρ_o)`

**Derivation.** For a source at infinity behind the hole, the ring is where the bend equals the viewing angle,
$\theta=\alpha(b)$, with $b\approx\rho_o\theta$ for a distant observer. With $\alpha=(4M/b)(1+(15\pi/16)M/b)$:

```math
\theta^2=\frac{4M}{\rho_o}\left(1+\frac{15\pi}{16}\frac{M}{\rho_o\theta}\right)\quad\Rightarrow\quad\theta=\theta_0\left(1+\frac{15\pi}{64}\sqrt{\frac M{\rho_o}}\right),\qquad\theta_0=\sqrt{\frac{4M}{\rho_o}},
```

using $\frac{M}{\rho_o\theta_0}=\frac12\sqrt{M/\rho_o}$. So the thin-lens ring is low by $(15\pi/64)\sqrt{M/\rho_o}\approx0.736\sqrt{M/\rho_o}$, a half-order
error, so its domain is far out: ρ_o ≥ ((15π/64)/tol)² M ≈ 5422 M at 1%.

**Measured** against the exact ring (`grkit-match::einstein_ring`):

| ρ_o/M | measured | predicted | (measured − predicted)·ρ_o/M |
|---|---|---|---|
| 1e2 | −6.284e-2 | −7.363e-2 | 1.08 |
| 1e4 | −7.245e-3 | −7.363e-3 | 1.18 |
| 1e7 | −2.327e-4 | −2.328e-4 | 1.19 |

The next term is $+1.19M/\rho_o$ (fitted, not derived; it collects the observer's finite distance, the bend beyond
the observer and the isotropic-versus-areal radius). It has the opposite sign, so the leading prediction bounds the
error and the domain needs no margin. Tested at 1, 2, 10, 100 × ρ_min.

## 5. Two holes: superposed boosted Kerr–Schild

### The metric

One Kerr hole at rest, Cartesian Kerr–Schild coordinates:

```math
\begin{gathered}g=\eta+f l\otimes l,\qquad f=\frac{2Mr^3}{r^4+a^2z^2},\\l_\mu=\left(1,\frac{rx+ay}{r^2+a^2},\frac{ry-ax}{r^2+a^2},\frac zr\right),\end{gathered}
```

with `l` null for both η and g. For a hole moving with constant velocity v, write the event's separation from the hole
at equal coordinate time, $\Delta=x-z(t)$; its rest-frame position is $X'=\Delta+\frac{\gamma^2}{\gamma+1}(v\cdot\Delta)v$ (rest-frame time does
not enter, the metric being stationary), and the covector boosts as

```math
l_0=\gamma(l'_0-v\cdot l'),\qquad l_j=l'_j+\frac{\gamma^2}{\gamma+1}(v\cdot l')v_j-\gamma v_j l'_0,
```

with f evaluated at X'. This is exact Kerr for constant v. Two or more holes:

```math
g=\eta+\sum_i f_i l_i\otimes l_i.
```

**Why it is not a solution.** For one Kerr–Schild term the Ricci tensor is linear in f, which is why one hole is
exact. With two, each lᵢ is null for η but not for the other hole's metric, and the products of the two fields in
the inverse metric and in the curvature are dropped. Near hole i the dropped terms are of order
$(m_j/d)$ times hole $i$'s own curvature, so the dimensionless residual should fall as M/d.

**Orbits are prescribed**, not evolved: inertial, or Kepler's circle for the pair (Ω = √(M/d³), centre of mass at the
origin, no post-Newtonian terms, no inspiral). For an accelerated worldline the boost uses the instantaneous
velocity at equal coordinate time; that adds an error of the order of the acceleration times the distance, about
M r/d² for a Keplerian pair (inferred, not separated in the tests). Superposed boosted Kerr–Schild initial data:
Matzner, Huq & Shoemaker, Phys. Rev. D 59, 024015 (1999).

### Measures of error, and what they show

**Vacuum residual.** $\varepsilon=\frac{\sqrt{|R_{\mu\nu}R^{\mu\nu}|}}{\sqrt{|R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta}|}}$, zero for any vacuum solution and coordinate-invariant,
relative to the local curvature. Equal masses (0.5 M each, a = 0.25 each):

| d/M | static pair, midpoint | static pair, 5 M from hole 1 | Kepler pair, 5 M from hole 1 |
|---|---|---|---|
| 10 | 0.128 | 0.138 | 0.122 |
| 20 | 0.0718 | 0.0351 | 0.0281 |
| 40 | 0.0382 | 0.0121 | 0.0094 |
| 80 | 0.0197 | 0.0050 | 0.0040 |
| 160 | 0.0100 | 0.0022 | 0.0019 |
| 320 | 0.0051 | 0.0011 | 0.0010 |

ε falls as M/d (halving with each doubling from d ≈ 80 M): about 1.6 M/d at the midpoint and 0.34 M/d near a hole.
The domain predicts $2M/d$ (`RESIDUAL_C = 2`, a bound fitted to these points, not derived). At 10 M the field
equations are wrong by about 13% of the local curvature, which is why 10 M is the edge of the domain and the
picture inside it is illustrative.

**Far ray, impact B past the whole pair** (static pair 20 M apart on the line of sight, against exact Schwarzschild
of the total mass):

| B/M | α exact | α pair − α exact | × B⁴/M⁴ |
|---|---|---|---|
| 100 | 4.12e-2 | 6.85e-6 | 685 |
| 200 | 2.03e-2 | 4.07e-7 | 652 |
| 400 | 1.01e-2 | 2.48e-8 | 635 |
| 800 | 5.02e-3 | 1.53e-9 | 627 |

The difference falls as B⁻⁴: the pair looks like one hole of its total mass from far away. Part of it is the
pair's real structure and part the superposition's error; they are not separated here.

**Near ray, past hole 1** (m₁ = 1, a = 0.5, b = 10 M, from x = −200 M to +200 M, against exact Kerr), with hole 2
(m₂ = 1) at distance d off the plane:

| d/M | Δα in plane | Δα out of plane | \|Δα\|/α₁ | × d/m₂ |
|---|---|---|---|---|
| 1000 | 1.58e-3 | −2.81e-3 | 4.9e-3 | 4.9 |
| 4000 | 3.79e-4 | −2.47e-4 | 6.9e-4 | 2.8 |
| 16000 | 9.39e-5 | −3.15e-5 | 1.5e-4 | 2.4 |

The bend tends to exact Kerr's, the relative difference falling as about 2.4 m₂/d. In exact GR a distant hole can act
near hole 1 only through its tidal field (equivalence principle), which for this window falls as 1/d² (hole 2 alone
bends this ray by 4.7e-6 at d = 16000 M). The 1/d part is therefore the superposition's error, the same order as the
residual, or the read-out of coordinate angles in a frame sheared by hole 2's nearly uniform O(m₂/d) field; the two
are not separated (inferred).

**Two pitfalls found while measuring**, recorded so they are not rediscovered:

- *Launch.* A ray launched with covariant momentum $p_y=p_z=0$ in the binary is tilted by about 2m₂/d in
  coordinate velocity; over the path length X that moves it off hole 1 by 2m₂X/d and adds a bend growing linearly
  with X. `rays::scatter` therefore launches by coordinate velocity along +x.
- *A ray from infinity is displaced by O(m₂) at hole 1, whatever d.* A ray passing a mass m₂ at distance d is pulled
  sideways by a distance of order m₂ by the time it reaches its closest point (the Newtonian analogue is GM/v²,
  independent of d). So comparing a binary ray from infinity with a single-hole ray of the same asymptotic impact
  parameter shows a bend difference that does not vanish as d → ∞ (−0.055 m₂ at b = 10 M). That is physics, not
  error: the comparison has to be local (the near-ray test above) or global (the far-ray test).

### Tested

- One hole with m₂ = 0: metric and Christoffel symbols bit-for-bit equal to `grkit_metric::KerrSchild`, and a traced
  ray identical to the last bit.
- A boosted hole (v = (0.3, −0.4, 0.2), a = 0.7): Ricci-flat to 1e-15 relative.
- The ray routine on a single hole: the exact Schwarzschild bend to 4e-14 at b = 10 M and 40 M.
- Residual ≤ 2 M/d at all tabulated points, ratio between d and 2d in [1.8, 2.3] from d = 80 M.
- Far ray: Δα·B⁴ in [550, 750] M⁴ for B = 200, 400, 800 M.
- Near ray: |Δα|/α₁ falls with d and stays below 6 m₂/d for d = 1000–8000 M.
- Kepler worldlines: centre of mass, separation, Ω and speeds.

### Inferred, not tested

- The instantaneous-boost error for accelerated holes (≈ M r/d²) is not separated from the superposition error.
- Spins are along each hole's rest-frame z axis only; tilted spins need a rotation, not written.
- The binary is not wired into the renderer yet; its tag will go into the meta files the same way.

## 6. Data: SXS numerical-relativity runs

The first **data** method (`grkit_methods::sxs`, tag kind `data`, evaluation `table`, with a `source` naming the run,
its DOI and the CC-BY 4.0 licence). Two runs, from the catalogue's Zenodo records:

- **SXS:BBH:0180**: equal masses, no spin, 28 orbits, Lev4 (Lev3 for comparison), doi 10.5281/zenodo.13159590.
- **SXS:BBH:0305**: q = 1.22, aligned spins +0.33 and −0.44 (GW150914-like), 15 orbits, Lev6 (Lev5),
  doi 10.5281/zenodo.13182440.

Shipped (730 KB in all, `crates/grkit-methods/data/sxs/`): the strain modes r h_ℓm/M (extrapolation order N = 2) as
amplitude and phase from the end of junk radiation to 120 M after the peak, at about 0.2 rad of (2,2) phase per
sample; m > 0 only, since for non-precessing runs $h_{\ell,-m}=(-1)^\ell\bar h_{\ell m}$; for the equal-mass run the odd-m modes
vanish by symmetry and are left out. Also the horizon centres, masses and spins (simulation coordinates and time,
gauge-dependent, not aligned with the waveform's retarded time), and the remnant. The raw HDF5 stays out of the
repository; `tools/sxs/sxs_import.py` rebuilds everything.

**Checks** (Python on the full-resolution data, and again in Rust on the shipped files, `tests/sxs.rs`):

| | SXS:BBH:0180 | SXS:BBH:0305 |
|---|---|---|
| remnant χ_f | 0.686430 | 0.692085 |
| Husa et al. 2016 fit (RMS 6.8e-3) | 0.686428 | 0.687509 |
| χ_f at the lower resolution | 0.686413 | 0.692102 |
| 1 − M_f (energy from infinite separation) | 0.048385 | 0.047983 |
| Husa et al. 2016 fit (RMS 4e-4) | 0.048388 | 0.048028 |
| E_rad in the waveform after junk, ℓ ≤ 8 | 0.041926 | 0.040023 |
| ADM energy − M_f | 0.042120 | 0.040321 |
| shipped modes' share of E_rad (Rust recomputes it to 1e-6) | 99.97% | 99.91% |
| kick, waveform −P/M_f | < 1e-8 (none) | 4.475e-4 |
| kick, metadata | < 1e-7 (none) | 4.475e-4, 1.8° apart |
| Kerr (2,2,0) QNM of the remnant, Mω | 0.553470 − 0.085423i | 0.555782 − 0.085172i |
| ringdown fit from t_peak + 15 M, relative distance | 4.4e-3 | 4.6e-3 |
| from t_peak + 25 M | 1.07e-3 | 1.14e-3 |
| from t_peak + 30 M | 7.0e-4 | 6.9e-4 |

- The remnant spin and the energy from infinity match the fits within the fits' stated errors; at equal masses
  without spin, to 3e-6. The fit formulas were copied from the paper (arXiv:1508.07250, eqs. 3.6–3.8) on 21 Dec 2026.
- The waveform energy is 0.5% (0180) and 0.7% (0305) short of ADM − M_f. The sign is right: the ADM energy includes
  the junk radiation and the radiation before the reference time, which the waveform here does not. Their size is not
  checked independently.
- The ringdown fit approaches the quasi-normal mode as it starts later, the distance halving about every 5 M, as the
  first overtone (damping about three times faster) dies away; it flattens near 7e-4. The floor is inferred to be
  mixing between spherical and spheroidal harmonics and numerical noise; not separated. The QNM is GRKit's own (section 7),
  equal to the `qnm` package's value to 1e-12.
- Downsampling error relative to each mode's peak: (2,2) 2e-5 to 8e-5; other modes up to 9e-4, and 7e-3 for the small
  (4,2) mode of 0180.

## 7. Exact: Kerr quasi-normal modes (`qnm.rs`)

`KerrQnm { l, m, n }.at(a)` returns Mω and the angular separation constant by Leaver's continued fractions (Leaver
1985), units 2M = 1 inside. The radial condition is taken in its n-th inversion and the angular one in its
(ℓ − max(|m|, |s|))-th, and the pair is solved jointly by Newton's method in (ω, A), continued in spin from the
Schwarzschild values in steps of 0.01. Depths 1200 (radial) and 150 (angular); each answer also reports how much it
moves when the depths double. Tagged exact (quadrature-like truncation, error estimate attached).

**Tested** (`tests/qnm.rs`):

- Against the `qnm` package (Stein 2019), 8 modes × 14 spins from 0 to 0.99 (`oracle/qnm_reference.csv`): relative
  difference ≤ 1e-11 for a ≤ 0.95, ≤ 5e-9 at a = 0.99 (worst (2,−2,0), 3.1e-9). Our depth change there is below 1e-14,
  so the gap at 0.99 is inferred to be the package's own tolerance, not ours.
- Within the Berti, Cardoso and Will 2006 fits for Mω and Q at their stated accuracy plus 0.2%; the one case past the
  stated value is Q of (3,3,0) at j = 0.99 (0.59% against a stated 0.42%), at the edge of the fits' range.
- Schwarzschild: 0.747343 − 0.177925i (ℓ = 2, units 2M = 1) and 1.198887 − 0.185406i (ℓ = 3), Leaver's table.
- The SXS ringdown test now uses this solver for the remnant (section 6).

## 8. Approximate: post-Newtonian inspiral (`pn.rs`, `pn_match.rs`)

`TaylorT4 { m1, m2, chi1, chi2, order }` integrates dx/dt and dΦ/dt = x^{3/2}/M for circular, aligned-spin orbits, with
the order stated in half-PN steps (7 = 3.5PN). Coefficients: Santamaría et al. 2010, eq. A3 (non-spin part equal to
Buonanno et al. 2009, eq. 3.6); spin terms only to 2.5PN, because the spin parts at 3PN and 3.5PN are incomplete there.
One departure: a₄ also holds the self-spin flux (1/16) Σ (mᵢ/M)² χᵢ² (Mikóczi, Vasúth and Gergely 2005, PRD 71, 124043,
eq. 9c), which eq. A3 leaves out. It is the same 2PN order as the spin–spin terms already there, and at most 1/16.
The harmonic-gauge separation r = M/γ with γ(x) to 2PN (Blanchet, Living Reviews, eq. 376) places the holes.
Tagged approximate, domain x ≲ 1/6 (it stops there).

`match_to_sxs` fits the time shift and phase offset over a 1500 M window early in the run (least squares in the (2,2)
phase); the dephasing is then read at fixed Mω₂₂.

| Δψ₂₂ (rad) at Mω₂₂ | 0.06 | 0.08 | 0.10 | 0.12 |
|---|---|---|---|---|
| 0180 (equal mass, no spin), 3.5PN | −0.005 | +0.006 | +0.009 | −0.026 |
| 0180, 3PN | +0.68 | +1.38 | +2.12 | +2.84 |
| 0180, 2PN | −0.80 | −1.22 | −1.52 | −1.76 |
| 0305 (q 1.22, χ 0.33, −0.44), 3.5PN | +0.011 | +0.048 | +0.083 | +0.088 |
| 0305, 2PN | +0.009 | +0.145 | +0.393 | +0.690 |

**Tested** (`tests/pn.rs`): the Newtonian order equals the closed form; 3.5PN tracks 0180 within 0.03 rad to
Mω₂₂ = 0.12, while 3PN and 2.5PN are off by more than 1 rad (consistent with Boyle et al. 2007, who found TaylorT4 at
3.5PN unusually close for equal masses); 3.5PN tracks 0305 within 0.1 rad; the PN orbit drives the superposed
Kerr–Schild binary (`SuperposedKerrSchild::pn_pair`), with the vacuum residual within a factor of 2 of the Kepler
circle's at the same separation (0.68).

**Inferred, not tested**: that 3.5PN at equal mass is closer than at 0305 because of the missing spin terms (plausible,
not separated from the mass-ratio effect); the harmonic separation is used as a Kerr–Schild coordinate separation,
which differs at O(M/d).

## 9. The merger demo (`grkit-render/src/merger.rs`)

SXS:BBH:0305 seen from 40 M, 20° above the orbital plane, every pixel traced backwards through one time-dependent
metric (`merger_movie` example; the page section is on the Pages site). Three regimes, set by the retarded time at the
holes:

1. **Approximate**, d > 10 M: superposed boosted Kerr–Schild holes on the 3.5PN orbit, matched to the run (section 8)
   and rotated so hole 1 meets the run's horizon AhA at the handover.
2. **Approximate band**, from d = 10 M (t_h = 2818 M) to 30 M after the common horizon (t_c = 3686 M): the same
   superposition, its holes blended over 30 M from the PN positions onto the run's horizon tracks; after the tracks end
   the holes are carried smoothly into the remnant's centre, and the metric blends into the remnant. GRKit has no model
   of the merger: this band is illustrative.
3. **Exact**: one Kerr hole with the run's remnant mass and spin, on the common horizon's track.

The (2,2) strain under the video is data. Waveform and horizon times are aligned at the strain peak and the common
horizon, which is approximate (they are different time coordinates).

Two choices that affect the picture, not the physics: traced backwards in ingoing Kerr–Schild coordinates, a ray that
would fall in hugs the horizon as t → −∞, so capture is called at 1.08 × √(r₊² + a²) from a hole's centre, and a ray
older than 300 M is taken as captured. The shadow's size is set by the photon orbits, well outside that, so this
changes the picture only at the shadow's edge (inferred, not measured). Hole tracks are C² cubic splines so the step
control does not stall at table knots.

## 10. Approximate: the whole signal of a merger, IMRPhenomD (`phenom_d.rs`)

`PhenomD::new(m₁/m₂, χ₁, χ₂)` is the model of Husa et al. 2016 (arXiv:1508.07250) and Khan et al. 2016 (arXiv:1508.07253) for the (2, ±2) modes of two holes on a
circular orbit with aligned spins, in frequency. Each part is known in its own way:

- **Up to Mf = 0.018**: post-Newtonian phase (TaylorF2 to 3.5PN) and amplitude, plus four terms of higher order in the phase and three in the amplitude, *fitted* to simulations.
- **From there to half the ringdown frequency** in the phase, and to the peak in the amplitude: simple functions with *fitted* coefficients. No expansion holds there.
- **Above**: a Lorentzian at the last hole's quasi-normal frequency and damping, with *fitted* widths.
- **The last hole**: mass and spin from Husa et al.'s *fits*. Its quasi-normal mode is GRKit's own, exact for that mass and spin (section 7).

The fitted coefficients are linear in η and quadratic in (χ − 1), 11 numbers each, copied from Khan et al.'s table V. `signal()` brings it to the time domain: a Fourier transform over at
least 20 rounds, with a taper before the first of them, and from 40 M after the peak on the last hole's mode alone, because what is left of the transform there is below its own ripple. Time is 0 at the greatest \|h₂₂\|.

**Tested** (`tests/phenom.rs`):

- Against LALSimulation 7.0.1.1, the detectors' own software, which was run and not read (`oracle/phenom_d_reference.py`): 12 binaries, 34 frequencies each. Amplitude to 9.2e-4 of itself, phase to 0.068 rad after
  the best line in frequency, which is a shift of time and phase. The phase is that far off because the paper prints six digits: changing the last of them at random moves it by up to 0.076 rad.
- Against the two shipped runs, from 1400 M before the peak to 40 M after it: mismatch 1.6e-4 (0180) and 4.3e-5 (0305), phase to 0.06 and 0.02 rad, amplitude to 5%.
- Against section 8's integration in time, which shares no code with it: 0.003 rad over 1000 M.

**Against eleven more runs** (`tools/sxs/compare_phenom.py`, run by hand because it fetches 1 GB): the table is in [labs.md](labs.md). The worst mismatch is 3.2e-3. Some of these runs were used to make the model, so for those this is no independent test
of it, only of this code.

**Inferred, not tested:** that the model is as good between the runs. Left out: precessing spins, eccentric orbits, tides, and all other modes.

## 11. Approximate: two holes into one (`coalescence.rs`)

A picture that goes with such a signal. The orbit's angle is half the signal's phase. Its size is the post-Newtonian separation at the signal's frequency plus M, because a radius in Kerr–Schild coordinates is M more than in harmonic ones,
and a logistic function of time takes it to nothing at the peak: that has two numbers, chosen to go through the horizons of the two shipped runs, and is no solution of anything. The metric is section 5's, η + Σ fᵢ lᵢ⊗lᵢ, and from 0 to 30 M after
the peak both terms turn into the last hole's. Two terms at one place with one spin are one term of the summed mass, so from 30 M on the metric is Kerr's.

**Light in half the variables.** Along a null ray p_t follows from the rest, so only x(t) and pᵢ(t) are left, with t the coordinate time:

```math
\frac{dx^i}{dt}=\frac{u^i}{u^t},\qquad \frac{dp_i}{dt}=\frac{\partial_i S}{u^t},\qquad S=\frac12\sum_k f_k(l_k\cdot u)^2\quad\text{at fixed }u=g^{-1}p.
```

Neither ∂_t g nor the holes' accelerations come in. For two terms g⁻¹ is closed (Woodbury), so `flow` needs no derivative of the ten components.

**Tested** (`tests/coalescence.rs`):

- `flow` against the geodesic equation with all derivatives of the metric by dual numbers: 1.5e-15.
- Whole rays against the general adaptive integrator, ten scenes: half of them to 5e-5 rad, 95% to 6e-4, the worst 0.13 rad beside a shadow's edge, and none ends elsewhere.
- From 30 M after the peak on, the components are Kerr's to 1e-10.
- The last hole's disc seen from straight above, from 20, 40, 70, 100 and 120 M: b = 4.761 to 4.764 M against 4.7636 M by the photon orbit without angular momentum. A ray counts as captured 1.08 √(r₊² + a²) from a hole, or twice that once it has been under way for 60 M more than the
  eye's distance, or anywhere after 260 M more. The two times used to be counted from the eye alone, 80 and 300 M, which made the disc 0.3% too large from 40 M and would have made it 0.7% too large from 100 M.
- The separation against the horizons of the two runs: within 0.44 M (0180) and 0.55 M (0305), from 800 M before the peak on. Simulation coordinates are a choice too, so this is a likeness and not an error.

**Not a solution** from about 10 M apart to 30 M after the peak: at 10 M the residual is already 13% of the curvature (section 5). What the picture shows there is an illustration.

## 12. A picture: gas round two holes (`gas.rs`)

Discs in the plane of section 11's orbit, one round each hole and a ring round both. No fluid is followed. Where gas can go round comes from the last stable orbit of each hole alone, from 0.9 of its Roche lobe (Eggleton 1983; Frank, King and Raine 2002, §5.11) and from a gap of two separations
(Noble et al. 2012). `trace_gas` finds where a ray goes through the plane by the cubic Hermite polynomial over the step, and gives the radius, the azimuth, the time and the shift $g=(p\cdot u_{\mathrm{eye}})/(p\cdot u_{\mathrm{gas}})$. The gas's velocity is Kepler's round its own hole, boosted with it, and its
clock that of the whole metric. `trace` itself is unchanged, bit for bit. `trace_through` is for gas with a thickness: it looks the layer up at some points of each step and tells
whoever asked of each bit of gas and of the length $\nu_{\mathrm{gas}}\,d\lambda$ of the ray's way through it. The assumptions, what is left out and all checks are in [labs.md](labs.md#gas-round-two-holes).

## 13. Approximate: gas that falls round two holes (`nested.rs`, `falling.rs`)

Bodies without weight in the plane of section 11's orbit, each on a geodesic of its own. Section 11's metric will not do for that. Near hole a the other one's field is almost even, Φ = m'/d. An even field slows clocks and lengthens rulers,
the hole's own included, and two fields that are added up leave that out. The error, Φ of the hole's own pull, is as large as the tide at the edge of a small disc, and such discs then fall apart at d = 20 M, where they should not.

**Each hole in the field of the other.** For somebody at rest beside it, a hole is like any other, with a mass m and a speed V of its own. In the isotropic coordinates of both, with $4s=1-N^2/\psi^4$ of the lonely hole at $(1+\Phi/2)^2r$ and $C=4\gamma^2s/(1+4\gamma^2sV^2)$,

```math
\psi=1+\sum\frac{m^\psi}{2r},\quad N\psi=1-\sum\frac{m^N}{2r},\quad m^\psi=\frac{m}{1+\Phi/2},\quad m^N=\frac{m(1-\Phi/2)}{(1+\Phi/2)^2},
```

```math
\alpha^2=N^2\Big(1-\sum CV^2+\sum s\,\mathbf a\cdot\mathbf e\Big),\quad \beta=-\sum C\,\mathbf w,\quad \gamma^{ij}=\psi^{-4}\Big(\delta^{ij}-\sum CV^iV^j\Big),\quad \mathbf w=\mathbf v-4s'\mathbf v',\quad \mathbf V=\mathbf w\,\frac{(1+\Phi/2)^3}{1-\Phi/2}.
```

Here **e** points from the hole and **a** is its acceleration. Φ in the corrections is multiplied by 1/(1 + (5 M/d)⁴), so that what is left at the end is one hole of section 11's last mass, at rest, without its spin. Neither hole has a spin here.

**What is exact, and what is derived.**

- One hole, at rest or moving, is exact: lapse, shift and space part are Lean's (`Falling.boosted_lapse`, `boosted_shift`, `boosted_space`) and SymPy's (`FAL-1`).
- A hole in an even field is exact (`Falling.in_an_even_field_psi`, `in_an_even_field_lapse`).
- For two, all that is of first order after Newton in harmonic coordinates comes out, for any places, velocities and accelerations (`FAL-2`, against Blanchet and Faye 2001).
- What is beyond that is a guess, and measured.

**The motion.** $H=\alpha\sqrt{1+\gamma^{ij}p_ip_j}-\beta^ip_i$ is $-p_t$ (`Falling.mass_shell`). Steps are by Runge and Kutta's rule, a tenth of a radian of a circle round the nearer hole at most, in halves of 4 M. With the holes held on a circle $-p_t-\Omega p_\phi$ is constant (`Falling.jacobi_constant`), which measures the steps. A body
counts as swallowed 2.5 m from a hole by the circumference, inside the orbit of light.

**Tested** (`tests/nested.rs`, `tests/falling.rs`, and `FAL-3` against 45 digits):

| | |
|---|---|
| Ricci tensor over the whole curvature, 5 m from either of two equal holes | 0.0011 at d = 15.9 M, 0.0005 at 24.2 M, as $d^{-2.1}$. Section 5's sum: 0.023 and 0.012 |
| `flow` against the geodesic equation with dual numbers | 7.8e-16 |
| a round of an orbit round one hole against `grkit-prec`'s closed form | 1.2e-4 rad from 8 to 20 M, 8.4e-8 from 30 to 45 M |
| Jacobi's constant over 2,000 M | 1e-10 for half of the bodies, 1.6e-7 for 90%, 1.3e-6 for all |
| widest and narrowest stable circles far from light's speed | within a tenth of Holman and Wiegert 1999 at all five ratios of the masses |

**Inferred, not tested:** that small discs end in nature where they end here, d ≈ 11 M for two alike without spin. Simulations with pressure and magnetic fields have them last to about 8.7 M. Below 8 M the space is an illustration.

## 14. Approximate: gas that pushes and rubs, as a fluid (`fluid.rs`)

Section 13's gas with pressure and friction, averaged over its height, on a grid in the plane of the orbit. D is how much gas there is to an area of the coordinates, **p** the momentum of a unit of mass and H section 13's Hamiltonian, so without the
last terms every bit of gas is on a geodesic:

```math
\partial_tD+\partial_i(Dv^i)=0,\qquad \partial_t(Dp_j)+\partial_i(Dp_jv^i)+\partial_j(Dc^2)=-D\,\partial_jH+\partial_i(\nu D\sigma_{ij}),\qquad v^i=\frac{\partial H}{\partial p_i},\quad \sigma_{ij}=\partial_ip_j+\partial_jp_i-\delta_{ij}\,\partial_kp_k.
```

**Given, not computed:** the warmth, $c^2=h^2\sum m/r$, so that every disc is h times as high as wide (heat from shocks leaves at once), and the viscosity, $\nu=\alpha cH$ with $H=c/\omega$, $\omega^2=\sum m/r^3$ (Shakura and Sunyaev 1973). Both act as
in Newton's mechanics. That leaves out corrections of the order of the potential, a fifth at 6 M, to forces that are themselves h² of the pull.

**Method.** Finite volumes. States at the faces by limited slopes; the two outer waves between them (Harten, Lax and van Leer 1983); Heun's rule in time. Cells are finest round the holes, and grow as a hyperbolic sine. Gas is taken out where
$\sum m/r\ge1/2.5$, which for one hole is section 13's 2.5 m and joins the two into one when the holes meet. Beyond the grid there is no gas: what friction drives over its edge is counted and does not come back.

**Proved** (`lean/GRKitChecks/Fluid.lean`): a row of cells changes only by what goes through its ends (`kept`), and where none comes in, what is left and what has gone are all that there was (`counted`); the flow through a face is the gas's own between like states and upwind where all waves go one way (`hll_consistent`, `hll_upwind`); no state at a
face has less than no gas (`limited_between`). **Derived** with SymPy (`FAL-4`): far from light's speed this is the usual thin disc, with its balance and its drift. That the steps converge is measured, not proved.

**Tested** (`tests/fluid.rs`):

| | |
|---|---|
| Riemann's shock tube, density ten to one, against the solution in closed form (`Fluid.tube_shock`, `tube_speeds`) | 0.0062, 0.0031, 0.0015 of the gas misplaced with 64, 128, 256 cells |
| Lynden-Bell and Pringle's ring, which viscosity spreads | with 256 cells each way 3.6% off, while the ring itself changed by 40% |
| a disc round one hole that moves | 6% and 2% of it elsewhere after two rounds, with 100 and 200 cells each way |
| gas that goes round across the edge of the grid | none comes in, and what is left and what has left are all that there was, to 1e-4 |
| the torque on a pair of equal masses in a ring of gas, against the eleven codes of [Duffell et al. 2024](https://arxiv.org/abs/2402.13039) | after one round −0.0070 (theirs −0.0072 ± 0.0001), from the eighth to the tenth −0.0047 (theirs −0.0046 ± 0.0001; an ignored test, some minutes) |
| the same on a graphics card in single precision, cell by cell up to 80 M (`labs/tools/check_fluid_gpu.mjs`) | 1.6e-6 of the gas and of its momentum |

**Its light.** Friction heats a unit of mass by $q=\tfrac12\nu\sigma_{ij}\sigma_{ij}=\nu(\sigma_{11}^2+\sigma_{12}^2)\ge0$ (`Fluid::heat`; round a lonely hole $\tfrac94\nu\omega^2$), which is what it takes from the motion (`FAL-5`), and that is taken to go
out as light at once. A layer of the depth τ with the even source $S=qD/(1-e^{-\tau})$ solves $dI/d\tau=S-I$ and is as bright as its heat whatever τ is (`Fluid.slab`, `slab_bright`). Heat that shocks leave besides is not counted. Tested: a ring against $\tfrac94\nu\omega^2$, and a patch of flow
against the work that friction does on it (`tests/fluid.rs`). Where this light goes is in [labs.md](labs.md#the-view-in-3d).

**Its way.** `Coalescence::trace_sheet` follows a ray back past both holes and tells of each bit of such a layer that it meets, $H/8$ apart at most: how high that lies, how long the way through it is for the gas, and the shift $g=-1/(p_\mu u^\mu)$. Derived with SymPy (`FAL-6`): on a circle round a lonely hole this $g$ is the usual $\sqrt{1-3m/r}/(1-\Omega L/E)$, and without gravity Doppler's. **Proved** (`Fluid.shifted`): what is kept along the ray is $I_\nu/\nu^3$, so a black body looks like one g times as hot and is $g^4$ times as bright. The fluid's velocities are turned into those by the clock that the light is followed by, $dt+2m\,dr/(r-2m)$ round a lonely hole.

**Inferred, not tested:** that a flat fluid with a given warmth shows what gas with a height does. At the edge of a small disc H is not small beside the distance over which the tide changes.

## 15. Approximate: clouds of gas that hold themselves together (`clouds.rs`, `ball.rs`)

Gas in three dimensions under its own gravity, which is Newton's: for a cloud of mass m and radius R it is off by about $2m/R$.

```math
\partial_t\rho+\nabla\!\cdot(\rho\mathbf v)=0,\quad \partial_t(\rho\mathbf v)+\nabla\!\cdot(\rho\mathbf v\mathbf v)+\nabla P=-\rho\nabla\varphi,\quad \partial_tE+\nabla\!\cdot((E+P)\mathbf v)=-\rho\mathbf v\!\cdot\!\nabla\varphi,\quad \nabla^2\varphi=4\pi\rho,\quad E=\tfrac12\rho v^2+\frac{P}{\Gamma-1}.
```

**A cloud** begins as Lane and Emden's ball, $P=K\rho^\Gamma$ in balance with its own gravity (`Ball`). K follows from the mass and the radius, $K\propto m^{2-\Gamma}R^{3\Gamma-4}$, so at the same radius $\rho\propto m$ and $P\propto m^2$.

**What it can carry** (`Star`, `last`). By Einstein such a ball obeys Tolman, Oppenheimer and Volkoff's equation, here with the pressure's function $h=\int dP/(\varepsilon+P)$ in place of the radius as what goes on. Along the balls of one Γ and one entropy the mass has a highest value, and what is past it gives way to the
smallest push. For $\Gamma=5/3$ that is at $R=3.716\cdot2m$, and for 1.4, 1.5 and 2 at 16.43, 6.735 and 2.332 times 2m. Near 4/3 it goes over into Chandrasekhar's $2m/R=(\Gamma-\tfrac43)/1.1245$.

**Method.** Finite volumes on an even cube of cells. Limited slopes, Harten, Lax and van Leer's waves with the contact restored (Toro, Spruce and Speares 1994), Heun's rule in time. The pressure is taken to a face along the slope that gravity gives it, and only the rest is limited (Käppeli and Mishra 2016). Poisson's equation by
multigrid, two rounds for each half of a step, from the last answer on; at the edge of the grid the potential is that of 8³ blocks of gas, each at its centre of mass. The work of gravity is counted by the gas that goes through the faces. What leaves the grid is counted and does not come back.

**Proved** (`lean/GRKitChecks/Clouds.lean`): balanced gas is not pushed (`balanced`, `still`); behind both outer waves the pressure is the same (`contact`); the pull on all the gas is a sum of flows through the grid's edge, so it has no pull on itself (`push_along`, `push_across`); gravity's work comes out of gravity's energy, as long as Poisson's
equation is solved (`work_counted`, `bound_energy`); a cloud made heavier as `weigh` does it stays in balance (`weighed`). **Derived** with SymPy: the balls of both kinds in 20 digits (`CLO-1`, `CLO-2`), the waves (`CLO-3`), the beginning as two points (`CLO-4`), the same three statements on a grid of numbers (`CLO-5`). That the steps converge is measured, not proved.

**Tested** (`tests/clouds.rs`):

| | |
|---|---|
| a cloud at rest, over four times $\sqrt{R^3/m}$ | the density of its middle swings by 12.7%, 5.7% and 3.3% with 32, 48 and 64 cells each way, where the cloud is 20, 30 and 40 cells wide |
| a cloud that goes along | keeps its speed to 1% and its density to 6% over 11 cells |
| Sod's shock tube | 0.0154 and 0.0082 of the gas misplaced with 32 and 64 cells, the same along each axis |
| Sedov's blast | the shell is within 6% of where it should be with 48 cells each way, and round |
| an even ball without pressure | falls in on time: to 0.35%, 1.0% and 2.5% of the size when it is 0.91, 0.77 and 0.58 of the first |
| the limit of a cloud | the mass over the radius to 0.3% and the middle's warmth to 0.2% of an independent integration, for six Γ |
| the same on a graphics card in single precision (`labs/tools/check_clouds_gpu.mjs`) | each cell to 5e-5 up to the crash with 48 cells each way, 5e-4 in it, 1.5% of the gas after 300 steps |

**Against another method.** The [stellar collision lab](../labs/stellar/README.md) has a head-on collision of two such balls by smoothed particles, 80,000 of them. The same on 96 cells each way (a comparison made once, in January 2027, and no test):

| | particles | cells |
|---|---|---|
| the whole energy at first ($-1.0797$ in closed form) | −1.0726 | −1.0788 |
| and while all gas is still on the grid | kept to 0.01% | kept to 0.2% |
| most heat, at t = 2.8 | 2.40 | 2.61 |
| highest density then | 5.8 | 6.8 |
| gas that gets away, by t = 5.6 | 3.1% | 3.1% |

The particles' gravity is softened, which is why they are bound less from the beginning.

**Inferred, not tested:** that the finest stirring of the two gases means anything. It changes with the cells, as it does in every method without viscosity.

## 16. Next steps (not started)

- Higher-order spin terms in TaylorT4, and modes beyond (2, ±2) in the signal of section 10.
- A measured error for the merger band: compare the superposed metric's vacuum residual along the rendered rays.
