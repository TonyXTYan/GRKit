# Exact light round a spherical mass, and where SRKit's gravity patch holds

17 Dec 2026. Built on `claude/lensing-2026-12-17`. Units: $m=GM/c^2$; every length is in units of `m` and
every time is `c t`. Numbers below come from `cargo run --release -p grkit-match --example compare` (tables in
[`lensing-vs-patch/tables.md`](lensing-vs-patch/tables.md)) and the plot from `tools/plot_compare.py`.

## What was built

- **`grkit-num`**: Carlson `R_F` (duplication), Legendre `K` and `F`, adaptive Gauss-Kronrod (G7/K15),
  root finding on a bracket. Deterministic, `no_std`, pure-Rust `libm`.
- **`grkit-schwarzschild`**: exact Schwarzschild null geodesics (general relativity). With $u=1/r$,
  $\left(\frac{du}{d\phi}\right)^2=2mu^3-u^2+\frac1{b^2}$. Periapsis and root gaps from a trigonometric form that stays well
  conditioned as $b\to b_c=3\sqrt3m$; swept azimuth from periapsis in one Carlson `R_F` (closed form);
  deflection from infinity $2\phi(\infty)-\pi$, or, for $b>20m$, from an integral with the `π` taken out analytically
  (no cancellation); coordinate time by quadrature after removing the turning-point singularity; captured legs
  ($b\le b_c$) with the cubic factored as $\frac{b_c^2-b^2}{b^2b_c^2}+2m\left(u-\frac1{3m}\right)^2\left(u+\frac1{6m}\right)$; images between two
  static points of any order (a root search on `b`, or on $\ln(b/b_c-1)$ near the photon sphere); launches from a static observer with capture by a photon
  sphere or a surface of radius `R`.
- **`grkit-match`**: the patch (flat space, index $n_p=1+2m/\rho$, as in the demo's `nullpath.js` and
  `lens.js`) with its rays in closed form, the demo's first-order (Born) bend, and the comparisons.

## Validation (all tested; 21 tests)

| check | what it pins | result |
|---|---|---|
| 40-digit oracle, 33 rows (`oracle/`) | deflection, sweep, time, captured legs, images; mpmath quadrature from the geodesic equations, Darwin's closed form inside the script | ≤ 2e-15 relative (near `b_c`: ≤ 4e-16/δ) |
| Darwin (1959) in Legendre `K`, `F` | the reduction and roots, $b=5.25\ldots50$ | ≤ 1e-15 |
| weak field $4\varepsilon+(15\pi/4)\varepsilon^2+(128/3)\varepsilon^3+(3465\pi/64)\varepsilon^4+(3584/5)\varepsilon^5+(255255\pi/256)\varepsilon^6$ | $b=300\ldots10^{10}$ | remainder $<2\times10^4\varepsilon^7$ |
| strong deflection (Bozza 2002) $-\ln\delta+\ln[216(7-4\sqrt3)]-\pi$ | log divergence at `b_c`, $\delta=10^{-3}\ldots10^{-8}$ | remainder $O(\delta\ln\delta)$ |
| $r_p-3m\approx m\sqrt{6\delta}$ | periapsis near the photon sphere | to $O(\sqrt\delta)$ |
| Weinberg first-order time | `c t` to `O(m)`; remainder shrinks 100× for 10× smaller `m` | yes |
| radial $ct=\Delta r+2m\ln\frac{r_2-2m}{r_1-2m}$ | time of $b=0$ rays | ≤ 2e-15 |
| capture $b<\max\left(b_c,\frac R{\sqrt{1-2m/R}}\right)$ | launches from `1e8 m` at $\pm10^{-9}$ of the edge, $R=0\ldots1000$ | exact |
| image ray sweeps its target; swept azimuth monotone in `b` on both branches | the premise of the root search | yes |
| SRKit `srkit-gr`: `deflection_angle`, `shapiro_delay_between` (Sun, SI) | first order agrees; exact − SRKit equals the second-order term $\frac{m^2R}{r_e r_r}\left[\frac{15}{4}\frac\theta{\sin\theta}-\frac4{1+\cos\theta}\right]$ (Teyssandier & Le Poncin-Lafitte 2008) | remainder at rounding (`1e-4` m of `3e11` m) |
| patch closed forms vs quadrature; patch series $4\varepsilon+2\pi\varepsilon^2+(32/3)\varepsilon^3$ | the patch's own rays | ≤ 4e-15 |
| patch with GR's isotropic index $\frac{(1+m/(2\rho))^3}{1-m/(2\rho)}$ | Fermat rays in flat isotropic space reproduce GR's sweep and time | 1e-8 (quadrature limit) |

Inferred, not tested: that the patch's radius is best matched to the isotropic radius (argued below; the
"areal" column of table B shows the alternative is worse for `R ≳ 4m`); Kerr as the next step.

## Matching the patch to Schwarzschild

In isotropic coordinates Schwarzschild space is conformally flat, so light obeys Fermat's principle in flat
space with $n(\rho)=\frac{(1+m/(2\rho))^3}{1-m/(2\rho)}=1+\frac{2m}{\rho}+\frac74\frac{m^2}{\rho^2}+\cdots$. The patch keeps the first term. So:
the patch's `ρ` is the isotropic radius ($r=\rho(1+m/(2\rho))^2$), its time is Schwarzschild `t`, the impact
parameter $b=n\rho\sin\psi$ is the same invariant $L/E$ in both, and a static observer's measured angles are the
isotropic coordinate angles. Comparisons are at equal `b` (bends), equal isotropic endpoints (delays), equal
isotropic surface radius (capture) and equal isotropic observer radius and viewing angle (near field).

The second-order gap is then exact: GR bends by $4\varepsilon+(15\pi/4)\varepsilon^2$, the patch by $4\varepsilon+2\pi\varepsilon^2$; the missing
$(7\pi/4)\varepsilon^2$ is the $\pi B/b^2$ from the $(7/4)m^2/\rho^2$ term of the index.

## Where the patch holds

![relative error of the bend and of the Einstein ring](lensing-vs-patch/error.png)

| quantity | patch traced (demo `lensMarch`, `nullPath`) | first-order Born (demo `lensBorn`, $4m/b$) |
|---|---|---|
| bend from infinity within 1% | $b>140m$ | $b>295m$ |
| bend within 10% | $b>16.6m$ | $b>30m$ |
| bend at $b=10m$ (grazing a body of radius ~9m) | −19% | −32% |
| bend at $b=6m$ (near the photon sphere) | −47% | −61% |
| Einstein ring seen from `ρ_o`, within 1% | $\rho_o>1200m$ | $\rho_o>5200m$ |
| Einstein ring from $\rho_o=20m$ | −8.5% | −12% |
| capture threshold, body of areal radius 10m | −1.9% | n/a |
| capture threshold, $R\le3m$ (compact, or a hole) | −26% to −52%: no photon sphere | n/a |
| delay between fixed points | ≤ 0.1% once `b ≳ 30m`, 2–10% inside `b ~ 10m` | chord formula: see below |

Short version: the patch is a good weak-field model, $O(m/b)$ relative error, and twice as good as the
first-order bend at the same `b`. It is not a strong-field model: below $b\approx15m$ it is off by more than 10%,
it has no photon sphere (it bends without limit only as $b\to2m$), and for any body more compact than `3m`
its capture threshold is a quarter to a half too small. A hole's dark disc comes out at half GR's size.

**The chord delay formula is a separate, larger problem.** $4m\operatorname{artanh}(R/(\rho_e+\rho_r))$ on the straight chord
(SRKit's `shapiro_delay_between`, the demo's `shapiroLen`) is first order *and* evaluated on the wrong path. Its
error is the "enhanced" second-order term $\approx-2m^2R/b_s^2$ (chord length `R`, chord impact parameter `b_s`), which
grows with path length: past $4mR/b_s^2\sim1$ the straight chord passes noticeably closer to the body than the
bent ray does, and the formula is off by percents (table C: +2.2% at $b=1000m$, $\rho=10^5m$; +14% at
$b=100m$, $\rho=3000m$). Tracing the patch ray instead stays within 0.1% there. At the game's lens star B
($`m=1\,\mathrm{m}`$) that crossover is a path of a few tens of metres past the limb.

## Recommendations

1. **For strong lensing in the demo, use the exact index rather than GRKit rays.** Replacing $1+2r_g/r$ by
   $\frac{(1+h)^3}{1-h}$, $h=r_g/(2\rho)$ (and its gradient) in `nullpath.js` and the remap's march makes the existing
   Fermat tracer exact GR for static observers: photon sphere, capture at `b_c`, rings, delays, all of it,
   with `ρ` read as the isotropic radius. The gradient is $\frac{dn}{d\rho}=-\frac h\rho n\left[\frac3{1+h}+\frac1{1-h}\right]$. The
   integrals are tested here (last row of the validation table); the JS change itself is not written or tested.
   It is one function per renderer; it turns the patch into general relativity for light, so it should be
   labelled as such. The index diverges at the horizon $\rho=m/2$, so rays stop at the surface, or just
   outside the horizon for a hole.
2. Keep the patch's index where its error is acceptable: rays with $b>150m$ (1%) or $>17m$ (10%).
3. Stop using the chord Shapiro formula for long grazing paths ($4mR/b_s^2\gtrsim0.2$); use the traced ray's time.
4. If the demo or the game needs a body with $R<3m$ (the demo's star C, $R=2.67m$), only the exact
   index or GRKit gives it a photon sphere; the patch gives the wrong capture edge by a third.
5. Next in GRKit: Kerr (Boyer-Lindquist; null geodesics reduce to Carlson integrals too, Gralla & Lupsasca
   2020). Spin breaks the conformal-flatness trick, so the index route stops working there.
   (Done since, 17 Dec 2026: `grkit-metric` and the Kerr camera in `grkit-render`.)
