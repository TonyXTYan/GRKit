# White holes, inner horizons and wormholes

Date: 25 Dec 2026. Crate: `grkit-bridges`. Every number here is printed by
`cargo run --release -p grkit-bridges --example passages`; what checks it is in section 6. G = c = 1, M is a mass in lengths.

**In short.** General relativity has spacetimes with a white hole, and spacetimes in which a body passes from one outside region to
another. No known astrophysical object is one of them. A hole that forms by collapse has the star's interior where the white hole and
the second exterior would be. So the models come in two kinds, and each carries its label in code (`MODELS`):

- **exact solution, idealised extension**: solves the vacuum or electrovacuum equations, but continues past what collapse makes;
- **speculative**: a metric written down first, with the matter read off afterwards. That matter breaks the null energy condition.

| Model | Label | What passes | What stops it | Matter |
|---|---|---|---|---|
| Maximal Schwarzschild | idealised | white hole → either exterior. Never exterior → exterior | the bridge closes before light crosses; no white hole in collapse | none |
| Time-reversed Kerr | idealised | outflow only | infalling light piles up on the past horizon | none |
| Maximal Reissner–Nordström | idealised | in through r₊, r₋; out through a white hole, elsewhere | infinite blueshift at r₋ | electric field |
| Black bounce, a < 2M | speculative | one way, through a moment of least area | no source; its second horizon is an inner one | breaks the null energy condition everywhere |
| Black bounce, a > 2M | speculative | both ways | no source; stability not shown here | the same |
| Ellis wormhole | speculative | both ways | unstable | phantom scalar field |
| Compact throat | speculative | both ways | no source; stability not shown here | the same as the bounce, but only for \|l\| < a |

## 1. Maximal Schwarzschild: a white hole, and a bridge nobody crosses

**Why there is more than the outside.** Radial light in Schwarzschild has t ∓ r* = const, r* = r + 2M ln|r/2M − 1|. Near r = 2M static time
runs away only as a logarithm, so exponentials of it are regular:

```math
\begin{gathered} V=e^{(t+r_*)/4M},\qquad U=-e^{-(t-r_*)/4M},\\ ds^2=-F\,dU\,dV+r^2d\Omega^2,\qquad F=\frac{32M^3}{r}e^{-r/2M},\\ -UV=\left(\frac{r}{2M}-1\right)e^{r/2M}.\end{gathered}
```

Nothing goes wrong at U = 0 or V = 0, so let both take either sign. That gives four regions:

| | U | V | |
|---|---|---|---|
| I | − | + | our exterior |
| II | + | + | black hole; every future ends at UV = 1, r = 0 |
| III | + | − | another exterior |
| IV | − | − | white hole; every past begins at UV = 1, r = 0 |

**No passage I → III.** For a future-directed causal vector F U̇V̇ ≥ r²|Ω̇|² ≥ 0, so U and V never decrease. I has V > 0 and III has V < 0.
The only order is IV → (I or III) → II. That is a proof, for every causal curve and not only for geodesics.

The slice T = ½(U + V) = 0 does join I and III through a sphere of radius 2M, the Einstein–Rosen bridge. But it is spacelike, and it changes: its
narrowest radius obeys (1 − r/2M) e^{r/2M} = T².

| T | 0 | 0.5 | 0.9 | 0.99 | 1 |
|---|---|---|---|---|---|
| narrowest radius / M | 2 | 1.7963 | 1.0340 | 0.3747 | 0 |

A clock at its middle lives 2πM in all, half of it after T = 0. The throat pinches off before light can cross (Fuller & Wheeler 1962).

**White-hole outflow.** A radial body with energy E has ṙ² = E² − 1 + 2M/r. For E² = 1 − 2M/R that is a cycloid, and the
coordinates close up into one formula which holds in IV, I and II alike (derived here, checked in `BRI-2`):

```math
\begin{gathered}r=\frac12 R(1+\cos\eta),\qquad \tau=\sqrt{R^3/8M}(\eta+\sin\eta),\qquad \alpha=\sqrt{R/2M-1},\\ V,-U=\left(\alpha\cos\frac\eta2\pm\sin\frac\eta2\right)\exp\left\{\frac r{4M}\pm\frac\alpha2\left[\eta+\frac R{4M}(\eta+\sin\eta)\right]\right\}.\end{gathered}
```

It leaves the white hole where tan ½η = −α and enters the black hole where tan ½η = +α. For R = 10M:

| r/M | where | τ/M | U | V | r integrated − r |
|---|---|---|---|---|---|
| 0.5 | white hole | −34.954838 | −5.890577e4 | −1.634847e−5 | start |
| 2 | horizon V = 0 | −33.700870 | −5.059542e4 | 0 | 5e−13 |
| 6 | exterior | −26.265238 | −1.366516e4 | 2.939670e−3 | −5e−12 |
| 10 | top | 0 | −24.36499 | 24.36499 | −9e−11 |
| 2 | horizon U = 0 | 33.700870 | 0 | 5.059542e4 | −1e−9 |
| 0.5 | black hole | 34.954838 | 1.634847e−5 | 5.890577e4 | −2e−9 |

It spends 67.401740 M outside. With E ≥ 1 it never returns; at E = 1 it takes 4M/3 from the singularity to r = 2M. Light goes out along U = const
with r affine; with impact parameter b < 3√3 M it escapes, above that it turns back inside r = 3M and falls in.

**What is wrong with it.** A white hole's beginning is a singularity in everyone's past, so its contents are arbitrary initial data: nothing
predicts what comes out. And it is exposed. Light that falls towards it can't enter, and piles up along V = 0. A body that comes out meets that light with
frequency raised by 1/(κΔτ), κ = 1/4M, a time Δτ after it crosses (section 3). Eardley (1974) concluded that in the early universe such a hole
soon turns into a black one. The shift is computed here; his conclusion is cited.

## 2. The same as a time reverse

If g(t, x) solves Einstein's equations, so does g(−t, x). `Eddington` has the coordinates v = t + ∫dr/A, which cover I and II; `TimeReversed(Eddington)` has
u = t − ∫dr/A and covers IV and I. `TimeReversed(KerrSchild)` is a rotating white hole, vacuum like Kerr. A white hole needs no new physics, only a different past.

## 3. Through a charged hole, and why not

A = 1 − 2M/r + Q²/r² has two zeros, r± = M ± √(M² − Q²), and grows without bound as r → 0. A neutral body with energy E feels ṙ² = E² − A, so it stops at

```math
r_{\min}=\frac{Q^2}{M+\sqrt{M^2+(E^2-1)Q^2}}<r_-,
```

and comes out again: through r₋ and r₊ of a *white* hole, into another exterior (Graves & Brill 1960). ṙ² depends on r alone, so out takes as long as in.
At E = 1, τ(r) = (Mr + Q²)√(2Mr − Q²)/3M² from the turn. A bound body repeats this every 2πM/(1 − E²)^{3/2}, whatever the charge:
75.8664 M at E = 0.9, one universe per period.

| Q/M | r₊ | r₋ | turn | τ, r₊ in to r₊ out | τ, r₋ in to r₋ out | κ₋M |
|---|---|---|---|---|---|---|
| 0.1 | 1.994987 | 0.005013 | 0.005000 | 2.666616 | 0.000050 | −39600.25 |
| 0.5 | 1.866025 | 0.133975 | 0.125000 | 2.632371 | 0.034295 | −48.2487 |
| 0.8 | 1.6 | 0.4 | 0.32 | 2.389333 | 0.277333 | −3.75 |
| 0.99 | 1.141067 | 0.858933 | 0.490050 | 1.613597 | 1.053070 | −0.1912 |

(M = 1, E = 1.) The test follows the body from 10 M in the ingoing chart, hands it over at the turn, where both charts have the same ṫ = E/A, and follows
it out to 10 M in the reversed one.

**Why this is not a way through.** A radial body measures frequency dv/dτ = (E + ṙ)/A for ingoing light of unit energy, and (E − ṙ)/A for outgoing. Their
product is 1/A, so at every horizon at least one diverges: the light that runs along the horizon. With A ≈ 2κ(r − r_h) and |ṙ| → |E|,

```math
\text{shift}\longrightarrow\frac1{|\kappa|\Delta\tau}\qquad\text{and, against the advanced time }v\text{ at which the light set out,}\qquad\propto e^{|\kappa_-|v}.
```

For Q = 0.8 M, E = −1, κ₋ = −3.75/M:

| Δτ left / M | shift | shift · \|κ₋\| · Δτ |
|---|---|---|
| 8.933e−2 | 5.0000 | 1.675 |
| 9.998e−5 | 2.6687e3 | 1.000583 |
| 1.000e−8 | 2.6667e7 | 1.000000 |

r₋ has two halves. A body that falls in from I has E > 0 and crosses the half where light from III is blueshifted. One pushed to E < 0 between
the horizons crosses the half where v → ∞: it receives everything that ever falls in from I, to the end of time, in a finite Δτ. A
real hole always has something falling in, if only the tail of its own collapse, and that decays as a power of v against the exponential. Hence r₋ is unstable (Simpson &
Penrose 1973), and with some outgoing radiation as well the mass function inside grows without bound (mass inflation, Poisson & Israel 1990). Whether what is
left can be crossed at all is a subtle question: for Kerr the metric stays continuous there (Dafermos & Luk 2017), while the tides diverge. Only the shift of a test ray is computed here.

**Kerr** has the same chain of regions, with the blueshift at its own r₋, and in addition a ring one can go round or through, to r < 0, with closed
timelike curves there. This is textbook knowledge, not computed here. The tests follow falling bodies
to their turn inside r₋: which half of r₋ a body meets depends on the sign of P = E(r² + a²) − aL_z there, as it does on the sign of E without spin.

## 4. The black bounce: one formula, three answers

Simpson & Visser (2019) put r² + a² for r² in Schwarzschild: A = 1 − 2M/√(r² + a²), spheres of area 4π(r² + a²), −∞ < r < ∞.

- **a > 2M**: A > 0 everywhere, a wormhole. From rest far away, r = 12 M to −12 M takes a traveller τ = 42.24 M at a = 2.2 M; static clocks say
  83.71 M. At a = 2.01 M those are 41.89 M and 181.63 M: the horizon is nearly there.
- **a = 2M**: the throat is a horizon, one way only.
- **a < 2M**: a black hole without a singularity. Between r = ±√(4M² − a²) r is a time, so the least sphere is a moment and not a place: one falls in, passes it, and
  leaves through the second horizon into another universe. This is the nearest thing here to "in at a black hole, out at a white hole".

The price: along radial light with affine parameter r, R_kk = −2a²/(r² + a²)², negative *everywhere*, horizons included. Static observers can find ρ ≥ 0 at the throat (a ≤ 4M); the violation is
in ρ + p. The second horizon has surface gravity −κ, so section 3's blueshift comes with it. That it is unstable is therefore expected (inferred, not computed).

## 5. Throats that stay open

Morris & Thorne (1988): ds² = −e^{2Φ} dt² + dl² + R(l)² dΩ², l the proper distance through. Their shape function is b = R(1 − R′²). From the curvature,

```math
\begin{gathered}8\pi\rho=\frac{1-(R')^2}{R^2}-\frac{2R''}{R},\qquad 8\pi p_l=\frac{(R')^2-1}{R^2}+\frac{2\Phi' R'}{R},\\8\pi(\rho+p_l)=-\frac{2(R''-\Phi' R')}{R}.\end{gathered}
```

**At the throat** R′ = 0 and R″ > 0 (it flares out), so ρ + p_l = −R″/4πR < 0, whatever Φ is. Light converges into a throat and diverges out of it, and only
negative energy density along the ray does that.

**Along the whole ray too.** With unit Killing energy k and affine λ (dλ = e^Φ dl), one integration by parts gives

```math
\int8\pi T_{kk}\,d\lambda=-2\int e^{-\Phi}\left(\frac{R'}{R}\right)^2dl<0,
```

since the end terms vanish where R → ∞. No choice of Φ or R gets round it. This is the static spherical case of topological censorship (Friedman, Schleich & Witt 1993):
passages need matter that breaks the averaged null energy condition.

| Throat (radius b₀) | 8πρ b₀² | 8π(ρ + p_l) b₀² | ∫8πT_kk dλ · b₀ |
|---|---|---|---|
| Ellis, R² = l² + b₀² | −1 | −2 | −π |
| compact, a = 2b₀ | −0.8750 | −1.8750 | −3.3435 |
| compact, a = b₀ | −2.7500 | −3.7500 | −3.6130 |
| compact, a = 0.1b₀ | −36.5 | −37.5 | −3.9531 |
| black bounce, a = b₀ = 2.2M | 0.8182 | −0.1818 | −π |
| black bounce, a = b₀ = 4M | 0 | −1 | −π |

**The compact throat** (`CompactThroat`, made for this crate) has Φ = 0 and R″ = (15/8a)(1 − l²/a²)² for |l| < a, and is *exactly flat* outside. So the exotic matter can be kept in a shell as thin as one
likes. It doesn't help: since ∫R″ dl = 2 and R ≥ b₀, the integral lies between −4/b₀ and 0 and tends to −4/b₀ as a → 0, while the density grows as 1/a. The volume energy is
∫ρ dV = −2b₀ + (355/1848)a. (It is not the mass seen from outside, which is zero.)

**Traveller's bill.** With Φ = 0 there is no weight and no radial tide. Across the motion the tide at speed v is γ²v²R″/R per metre, so it sets the speed. For b₀ = a = 10 m, one g
across 2 m allows 16.2 m/s; 200 m from station to station takes 12.4 s, and clocks differ by 2e−14 s. The matter needed is −2.4e28 kg, about minus thirteen Jupiters.

**Light.** Ellis's wormhole passes light with b < b₀ and turns back the rest (`EllisWormhole::deflection`). A ray that passes sweeps 2(b/b₀)K(b/b₀):

| b/b₀ | 0.1 | 0.5 | 0.9 | 0.999 |
|---|---|---|---|---|
| angle | 0.314949 | 1.685750 | 4.104988 | 8.982202 |

(π would be a straight line; a small b sweeps little since the ray goes through and does not go round.)

**Is any of it possible?** Quantum fields do have negative energy densities, but the quantum inequalities bound how much for how long, and applied to wormholes they leave throats of about the
Planck size or matter in absurdly thin layers (Ford & Roman 1996). Ellis's solution (1973) has a source, a scalar field with the wrong sign of kinetic energy, and is unstable: disturbed, it
collapses to a black hole or inflates (Shinkai & Hayward 2002). For the other two no field theory is given, so the question of stability can't even be put. All this is cited, not computed.

## 6. What is checked, and how

| Claim | Check |
|---|---|
| Kruskal metric | pulled back from Schwarzschild in SymPy (`BRI-1`); Ricci-flat and K = 48M²/r⁶ at 1e−11 in all regions and on the horizons; r against Lambert's W at 40 digits, a few ULP |
| outflow | SymPy: norm, energy and −UV along the closed form (`BRI-2`); quadrature of τ and t; integration through both horizons to 1e−9 in r at the top |
| no passage I → III | the argument above; 1000 random causal geodesics from all four regions |
| charged bounce | SymPy (`BRI-3`), quadrature to 1e−13, integration through four horizons to 1e−7 |
| which bodies cross r₋ in Kerr | four values of L_z either side of P = 0, the turn against the root of the radial potential |
| blueshift | limit in SymPy; shift·κΔτ → 1 to 1e−7; d ln ω/dv = 3.75 to 1e−4 along an integrated orbit |
| matter and tides | SymPy from the Christoffel symbols (`BRI-4`); the crate's Einstein and Riemann tensors to 1e−13 |
| null-energy integral | closed forms, the integration by parts, mpmath quadrature (`BRI-5`) |
| crossings | integrated geodesics, both ways, against quadrature to 1e−8 |

`cargo test --release -p grkit-bridges`, and `python3 oracle/cas/run.py BRI`. Nothing here is proved in Lean.

**Inferred, not tested.** That the black bounce's second horizon is unstable: it has the inner horizon's surface gravity and blueshift, but no perturbation was followed.

**Limits.**

- Test bodies and test rays on fixed metrics. No back-reaction: no mass inflation, no collapse of a throat.
- Spherical, but for the time reverse of Kerr.
- `Kruskal` holds r to `f64` accuracy in every number type, ends near r = 1400 M, and returns NaN in balls: it has no error bound to give. The two static wormhole metrics do give enclosures.
- Beyond the horizon `Shape` has no meaning (no static observer); use `ricci` on `Eddington`.

## 7. Open questions

- Compute mass inflation? The simplest honest version is two crossing null shells (Poisson & Israel's model needs only ordinary differential equations). It would turn "cited" into "computed" in section 3.
- Evolve Ellis's wormhole in spherical symmetry, to show its collapse instead of citing it?
- Maximal Kerr: a chart that covers the ring and r < 0, or leave it in words?
- Should the labels here become `grkit-methods` tags? Its three kinds (exact, approximate, data) have no word for "exact but unphysical".

## References

- M. D. Kruskal, Phys. Rev. 119, 1743 (1960); G. Szekeres, Publ. Math. Debrecen 7, 285 (1960).
- R. W. Fuller & J. A. Wheeler, Phys. Rev. 128, 919 (1962).
- J. C. Graves & D. R. Brill, Phys. Rev. 120, 1507 (1960).
- M. Simpson & R. Penrose, Int. J. Theor. Phys. 7, 183 (1973); E. Poisson & W. Israel, Phys. Rev. D 41, 1796 (1990); M. Dafermos & J. Luk, arXiv:1710.01722.
- D. M. Eardley, Phys. Rev. Lett. 33, 442 (1974).
- H. G. Ellis, J. Math. Phys. 14, 104 (1973); H. Shinkai & S. A. Hayward, Phys. Rev. D 66, 044005 (2002).
- M. S. Morris & K. S. Thorne, Am. J. Phys. 56, 395 (1988).
- J. L. Friedman, K. Schleich & D. M. Witt, Phys. Rev. Lett. 71, 1486 (1993); L. H. Ford & T. A. Roman, Phys. Rev. D 53, 5496 (1996).
- A. Simpson & M. Visser, JCAP 02 (2019) 042, arXiv:1812.07114.
