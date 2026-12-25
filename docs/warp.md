# Warp bubbles: a toy geometry

Date: 25 Dec 2026. Crate: `grkit-warp`. The numbers below are printed by `cargo run --release -p grkit-warp --example warp`, unless marked otherwise.

**The metric is prescribed and the matter solved for.** Einstein's equation can be read from left to right: choose a metric, and `T = G/8π` says what matter it needs. Any metric is a "solution" that way. Alcubierre (1994) chose one in which a flat bubble is carried along at any speed, and the matter comes out with negative energy density. That is the whole claim. Nothing here says that such matter exists, that a bubble can be started, steered or stopped, or that it would survive its own quantum fields. It is a clean example for horizons, frequency shifts and energy conditions, and not a propulsion proposal.

Units: G = c = 1 and one length unit, the same for times and energies. Signature (−, +, +, +), Misner–Thorne–Wheeler curvature signs. `v` is a coordinate speed, in units of c.

## 1. The metric

Take flat space at every instant and let it flow. If the points of space move with velocity `β(t, x)`, then a clock carried along has `dx = β dt`, and

```text
ds² = −dt² + |dx − β dt|².
```

Three things follow at once.

- A clock that rides the flow reads `t` (put `dx = β dt`). Its momentum is `p_μ = (−1, 0, 0, 0)` for ever, because `dp_μ/dτ = ½ ∂_μ g_αβ u^α u^β` is the gradient of a square, `|dx − β dt|²`, at a place where the square is zero. So it falls freely. These are the Eulerian observers, with `n = ∂_t + β·∇`.
- Each slice of constant `t` is Euclidean, so all curvature is in the gradients of `β`. A uniform `β` is flat spacetime seen from a moving frame.
- `det g = −1`.

Now make a ball ride through at speed `v`: with `X = x − vt` and a profile `f(r)`, 1 inside and 0 outside,

| `Flow` | β | expansion ∇·β |
|---|---|---|
| `Alcubierre` (1994) | `v f x̂` | `v f′ X/r`: contraction ahead, expansion behind |
| `Natario` (2002) | `v [(f + ½ r f′) x̂ − ½ (f′/r) X (X, y, z)]` | 0 |

Both have the same inside, the same outside and the same `β` on the axis. So whatever they share cannot be due to space expanding behind the ship. That includes the speed, the horizon on the axis and the negative energy.

| `Shape` | f | smoothness |
|---|---|---|
| `Tanh` (R, σ) | Alcubierre's `[tanh σ(r+R) − tanh σ(r−R)]/(2 tanh σR)`, evaluated as `1/(1 + sinh²σr/cosh²σR)`: the same function, even in r, with no cancellation. Tails `e^{−2σ(r−R)}` | analytic |
| `Wall` (inner, outer) | 1, then `q⁴(35 − 84q + 70q² − 20q³)` with `q = (outer − r)/(outer − inner)`, then 0 | C³; exactly flat inside and out |

Charts: `Lab` (t, x, y, z), inertial far away; `Comoving` (t, X, y, z), where nothing depends on t, so `E = −p_t` is conserved.

**The passenger.** At the centre `β = v x̂` with zero gradient. So the passenger is in free fall, their clock agrees with clocks far away at any `v`, and they feel no tide: `R^i_{0j0} = 0` there for any smooth profile (SymPy, and to 1e-13 in the code). For `Wall` the whole inside is exactly flat.

## 2. The matter

With flat slices the constraint `G(n, n) = ½(θ² − θ_ij θ_ij)`, `θ_ij = ∂_(i β_j)`, gives the energy density that Eulerian observers measure. With `c = X/r`, `s² = (y² + z²)/r²`:

```text
Alcubierre   ρ = −(v²/32π) f′² s²
Natário      ρ = −(v²/32π) [3 f′² c² + (f′ + ½ r f″)² s²]
```

It is nowhere positive, for any `v`, slow or fast. For Alcubierre it sits in a ring around the waist and vanishes on the axis.

**Null energy.** For light along the axis, `k = n ± x̂`,

```text
8π T(k, k) = −v² (∇⊥f)² ± v ∇⊥²f.
```

The two senses add to `−2v² (∇⊥f)² < 0`, so one of them is always negative off the axis where `f′ ≠ 0`. No observer dependence is left in that statement. The second term is linear in `v`: going slowly doesn't cure it.

**Added up over a slice** (angles: `⟨s²⟩ = 2/3`, `⟨c²⟩ = 1/3`, then one integration by parts):

```text
Alcubierre   ∫ρ d³x = −(v²/12) ∫ r² f′² dr
Natário      ∫ρ d³x = −(v²/12) ∫ r² f′² dr − (v²/48) ∫ r⁴ f″² dr
Wall         ∫ r² f′² dr = (19600/w) [(a² + a w)/12012 + w²/45045],   a = inner, w = thickness
Tanh         ∫ r² f′² dr = (σ/3) [R² + (π² − 6)/(12σ²)]   up to terms in e^{−2σR}
```

So the cost grows as R²/w for Alcubierre, and as R⁴/w³ for Natário. In kilograms, for a bubble flat out to 100 m at `v = 1` (scale by v²):

| wall | Alcubierre | Natário |
|---|---|---|
| 100 m | −4.15e28 | −4.59e29 |
| 10 m | −2.02e29 | −8.73e31 |
| 1 m | −1.85e30, minus 0.93 Suns | −7.29e34 |
| 1 cm | −1.83e32 | −7.14e40 |

This is not a mass that anyone outside could weigh. Beyond `Wall` the metric is exactly flat, so the mass seen from far away is zero.

## 3. Light

`E = −p_t` is conserved in the co-moving chart. For light of frequency ω and direction n̂ according to the Eulerian observer on the spot, `ω = −n^μ p_μ` gives

```text
E = ω (1 + w·n̂),   w = β − v x̂.
```

At the centre `w = 0`, far away `w = −v x̂`. Hence, whatever the path and whatever the profile,

```text
ω_centre / ω_far = 1 − v n_x = 1 + v cos(angle between the source and the direction of flight).
```

It is the classical Doppler formula for a moving receiver, with no γ, because the passenger's clock runs at the rate of the far ones. The light comes from ahead raised by at most 1 + v, not by √((1+v)/(1−v)).

The direction does need the path. `Wall::new(1, 1.5)`, Alcubierre:

| v | looking (from ahead) | the light set out from | frequency ratio |
|---|---|---|---|
| 0.5 | 45° | 45.1897° | 1.35238 |
| 0.5 | 135° | 134.6147° | 0.64883 |
| 2 | 45° | 46.6023° | 2.37412 |
| 2 | 120° | 113.0168° | 0.21800 |
| 2 | 150° | 119.9641° | 1.09e-3 |
| 2 | 180° | nowhere: held at X = −1.25 | 0 |

For `v = 2` the whole rear view, up to 180°, shows sky that lies less than 120° from the direction of flight (`cos = −1/v`). The rest of the sky is unseen. A ray that starts across the axis (`p_X = 0`) stays so in Alcubierre's flow, hence 90° ↦ 90° exactly.

A thin wall acts as a refracting surface: the momentum along it and `E` are the same on both sides. Rays from the centre meet it head-on, so in the thin limit they aren't bent at all.

**Slow bubbles beat light too.** Light sent forwards along the axis covers `dX/dt = 1 − v(1 − f)`. At `v = 0.5` a ray through this bubble comes out 1.283 ahead of one that went beside it. Olum (1998) proves that beating light in this sense needs negative energy, which is consistent with section 2.

## 4. Faster than light: horizons

For `v > 1` the forward ray stands still where `f(r_H) = 1 − 1/v`. Near there `d(r_H − X)/dt = −κ (r_H − X)`, `κ = v |f′(r_H)|`:

| t | r_H − X | frequency for the observer there |
|---|---|---|
| 1.0010 | 2.49e-1 | 1.00 |
| 2.0001 | 7.00e-5 | 1.63e3 |
| 3.0010 | 1.10e-8 | 1.04e7 |
| 4.0009 | 1.75e-12 | 6.55e10 |

(v = 2, wall 1 to 1.5: r_H = 1.25, κ = 8.75.) The frequency is `1/(1 − v(1 − f))` and grows as `e^{κt}`. Yet `X = λ` along this ray, with λ affine: it gets to `r_H` at a finite affine parameter. The coordinates run out there, not the ray, so an eternal bubble with `v > 1` in these charts is an incomplete spacetime.

Behind, at `X = −r_H`, it is the other way round. Forward rays creep away from it, so the passenger looking back sees light that left there ever longer ago, with frequency falling to zero.

Three surfaces should be kept apart.

1. **The sphere `r = r_H`** is where `g_tt = 0` (Alcubierre's flow). Outside it a body cannot hold still relative to the bubble. It is an ergosurface, not a horizon.
2. **The edge of the passenger's signals** touches that sphere only at `(r_H, 0, 0)`. Elsewhere it lies outside: signals that miss the axis are swept round. It is ruled by the rays with `E = 0`, and beyond the bubble `E = 0` reads `n_x = 1/v`. So it opens into a Mach cone of half-angle `asin(1/v)`.
3. **The edge of what the passenger sees** is the mirror image of (2) in X, because the metric is unchanged by `t → −t`, `X → −X`.

Clark, Hiscock & Larson (1999) found both cones, and the likeness to Mach's, by tracing rays. The angle in closed form, `E = 0`, and the apex are worked out here.

| v | r_H | κ | half-angle | apex, Alcubierre | apex, Natário |
|---|---|---|---|---|---|
| 1.1 | 1.364810 | 2.36464 | 65.380° | 1.550558 | 1.495081 |
| 1.5 | 1.289033 | 6.09418 | 41.810° | 2.061979 | 1.827471 |
| 2 | 1.250000 | 8.75000 | 30.000° | 2.708507 | 2.219525 |
| 5 | 1.175047 | 16.49047 | 11.537° | 6.497073 | 4.004542 |
| 10 | 1.139301 | 22.73190 | 5.739° | 12.602057 | 6.037136 |

(The apex is where the straight cone outside would close, not a point of the surface.) For `v < 1` none of these exist, and at `v = 1` exactly the forward ray creeps up on the outer edge of the wall by a power law.

**What this means for a ship.** The front of the wall lies outside the passenger's future. They cannot make it, steer it or switch it off: whatever holds it up must have been put along the route beforehand, by someone slower than light. This argument is Krasnikov's (1998), and Everett & Roman's (1997). What the code shows is only the causal boundary.

**Dust in the way.** A grain at rest in the lab at distance ρ from the axis is dragged forward by `∫ f/(1 − f) dX`, whatever `v` is (Alcubierre's flow): 0.653 at ρ = 1.25, 14.4 at ρ = 1.1, for the wall from 1 to 1.5. If ρ ≤ 1 it never comes out: it enters the front of the wall and closes on the flat inside for ever. So the bubble collects what it meets. McMonigal, Lewis & O'Byrne (2012) work out what that does on arrival.

## 5. Why not to build one

Computed here: the energy density is negative for every `v ≠ 0`, the null energy condition fails, the amounts are astronomical for thin walls, and a fast bubble cannot be controlled from inside.

From the literature, not tested here:

- **Quantum inequalities.** Pfenning & Ford (1997): if negative energy obeys the bounds known for free quantum fields, the wall can be only a few hundred Planck lengths thick. Put a wall of one hundred (1.6e-33 m) into the formula above and 100 m of bubble at `v = 1` needs about −1e63 kg, more than all ordinary matter in the observable universe (about 1e53 kg).
- **Instability.** Finazzi, Liberati & Barceló (2009): for a bubble that is formed and goes faster than light, the renormalised stress of a quantum field grows exponentially near the front wall, and the passenger sits in a flux of Hawking-like radiation.
- **Causality.** Everett (1996): two bubbles, each faster than light in a different frame, can make closed timelike curves. A single bubble at constant velocity has none: `t` increases along every timelike curve, because `g^tt = −1`.
- **Not only this metric.** Santiago, Schuster & Visser (2022) show that the null energy condition fails for generic warp drives of this kind (unit lapse, flat slices).

Inferred, not tested: curvature in the wall is of order `v²/w²`, so in a wall one metre thick at `v = 1` the tidal acceleration is of the order of 1e17 m/s² per metre. A ship had better stay inside.

## 6. Checks

| Claim | Check |
|---|---|
| `Tanh` is Alcubierre's profile | SymPy; `f`, `f′`, `f″` against `tanh` in mpmath; 150 digits in `BigF` |
| Metric, inverse, charts | `det g = −1`, `g⁻¹g = 1`, lab and co-moving tensors related by `x = X + vt` |
| Einstein tensor | 16 components at 24 points against SymPy's for a general flow, to 1e-12 of the largest |
| ρ, expansion, `T(k, k)` | closed forms in SymPy for any f(r); against the crate's own Einstein tensor and the constraint |
| Total energy | SymPy (shell by shell); mpmath; and a two-dimensional quadrature of the numerical Einstein tensor, to 1e-9 |
| Free fall of the centre and of dust | geodesics integrated in the lab chart; drag against quadrature |
| Frequency shift | measured at the end of integrated rays, both flows, v up to 2, to 1e-9 |
| Rays | three other routes: ray optics in a moving medium (`dX/dt = n̂ + w`, `dp/dt = −∇(w·p)`) in the crate's tests and in 30-digit mpmath, and the time-dependent lab chart; thin-wall refraction, with an error falling as the thickness |
| Times along the axis, lead | quadrature against integrated rays and mpmath, to 1e-9 and 1e-11 |
| Horizon | closed form `sinh σr_H = cosh σR/√(v − 1)` for `Tanh`; exponent κ; blueshift; `X = λ` |
| Mach cone | angle; 30 rays from the centre per bubble, all behind it and up to 1e-4 from it; the apex against mpmath to 1e-8 |

Reproduce: `cargo test -p grkit-warp --release` and `python3 oracle/cas/run.py WRP` (SymPy and mpmath, about half a minute).

## 7. Domain and limits

- Constant velocity only. The bubble is eternal, so nothing is said about starting, stopping or steering, and that is where the hard questions are.
- No back-reaction: neither light nor dust nor quantum fields act on the metric.
- `v` may be any finite number. For `v < 0` the bubble goes the other way, and `horizon_radius` and `mach_cone` return NaN: use the mirror image.
- `Tanh`: `σR ≤ 300`. The inside is flat only to about `e^{−2σR}`.
- `Tanh` isn't certified: in a certified ball its series is cut off with no bound. `Wall` is, and returns NaN if a ball straddles an end of the wall.
- Rays are integrated, not certified: 1e-12 per step, about 1e-9 at the end. A ray that lingers at the horizon until its frequency has grown by 1e150 ends as `Fate::Failed`.
- `null_energy_axial` and `dust_drag` are for Alcubierre's flow. `matter::stress` does any vector, in either.
- `axis_time` treats forward light that starts outside a fast bubble's horizon as never arriving, also where it would be swept backwards to the given point.

## 8. Open questions

- A bubble that speeds up needs `v(t)`. The metric is as easy to write, but `E` is no longer conserved and the matter includes the push. Worth doing only if the question is what happens at `v = 1`.
- `grkit-methods` tags every method exact, approximate or data. A prescribed metric is none of these. It is exact as geometry, and its matter is not known to exist. It would need a fourth word, for instance "prescribed".
- The extension of the fast bubble beyond `r_H`, and what lies there, isn't computed.

## References

M. Alcubierre, *Class. Quantum Grav.* 11, L73 (1994). J. Natário, *Class. Quantum Grav.* 19, 1157 (2002). A. E. Everett, *Phys. Rev. D* 53, 7365 (1996). M. J. Pfenning & L. H. Ford, *Class. Quantum Grav.* 14, 1743 (1997). A. E. Everett & T. A. Roman, *Phys. Rev. D* 56, 2100 (1997). S. V. Krasnikov, *Phys. Rev. D* 57, 4760 (1998). K. D. Olum, *Phys. Rev. Lett.* 81, 3567 (1998). C. Clark, W. A. Hiscock & S. L. Larson, *Class. Quantum Grav.* 16, 3965 (1999), on what the passenger sees. S. Finazzi, S. Liberati & C. Barceló, *Phys. Rev. D* 79, 124017 (2009). B. McMonigal, G. F. Lewis & P. O'Byrne, *Phys. Rev. D* 85, 064024 (2012). J. Santiago, S. Schuster & M. Visser, *Phys. Rev. D* 105, 064038 (2022).
