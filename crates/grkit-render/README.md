# grkit-render

Multithreaded Rust port of the first-person demo's offline lens renderers (`tools/lensfan-render.mjs`,
`lensorbit-render.mjs`, `lensslingshot-render.mjs` on the demo's `claude/dev` at 31de541), plus closed-form
tables for drawing and a check of the ray tables against the closed forms. The renderers draw frames; they make
no arrival decisions.

```text
grkit-render fan   patch|gr W H out.bin                  [--sky=exact|pixel]
grkit-render orbit patch|gr W H out.bin y0 y1            [--sky=exact|pixel]
grkit-render sling patch|gr|patch-local W H outdir f0 f1 [--sky=exact|pixel]
grkit-render check [rows]
grkit-render kerr  A R THETA_DEG W H out.bin [--fov=DEG] [--ss=N] [--max-order=N] [--beta=br,bth,bph]
                   [--yaw=DEG] [--pitch=DEG] [--ppm=preview.ppm]
                   [--shade=none|bolometric|blackbody] [--frame=zamo|static] [--disc=RIN|isco,ROUT[,TPEAK_K]]
                   [--exposure=X] [--gppm=g.ppm] [--gspan=OCTAVES]
```

Output files have the Node renderers' names and layouts, so the demo's compose scripts read them unchanged.

## What it is

Light is traced as Fermat optics in isotropic coordinates: the index is `(1 + h)³ / (1 − h)`, `h = m / 2ρ`, for
Schwarzschild (exact for static observers) and `1 + 2m/ρ` for SRKit's gravity patch (a gravity patch to SR, not
GR). A static observer's angles are coordinate angles, and coordinate light time is `∫ n dσ`.

The Node renderers already use the planar symmetry: each frame traces one table of rays in the eye's plane
(rows in viewing angle θ, nodes every `step` along each ray, trapezoid light time), and every pixel and point
source is looked up in that table by its angle from the centre. So the "tabulate per eye radius" speed-up was
already in the JavaScript. What cost time was the per-pixel beam search (75–90% of a frame) and the row tracing;
this crate runs both on every core.

### Bit-faithful port

With no `--sky` flag the output is byte for byte the Node output. That needs V8's `Math.hypot` (max scaling and
compensated summation), fdlibm elementary functions (the `libm` crate), the same f32 storage of the table, the
same operation order, the LCG star field in doubles, JS `Math.round`, and JS map insertion order. Tests pin small
frames to Node's bytes (`tests/node_frames.rs`).

Measured on a 4-core cloud x86 box, Node 22 against Rust 1.85 release, same machine:

| frame | Node | Rust, 1 thread | Rust, 4 threads | bytes |
|---|---|---|---|---|
| fan GR 1024×768 | 12.0 s | 5.3 s | 1.5 s | identical |
| fan patch 1024×768 | not timed | | 1.5 s | 1 pixel differs by 1 f32 ulp in one sky colour |
| orbit GR 640×400 | 27.1 s | 12.8 s | 3.9 s | identical (.bin; .json equal as data, measured 17 Dec before the `method` tag was added) |
| orbit patch 640×400 | not timed | | 3.9 s | identical |
| slingshot GR 640×400, frames 75–76 | 5.3 s setup + about 10 s a frame | 12.5 s | 3.9 s (1.4 s setup + 1.2 s a frame) | identical .bin and .map |

Since 21 Dec 2026 every meta file also carries a `"method"` object, the `grkit-methods` tag of the lens
model (exact Schwarzschild, or SRKit's gravity patch tagged approximate); `fan` and `kerr` write one beside the
frame (`<out>.json`). The Node renderers have no such key.

So the port alone is about 2.2× and four threads add about 3.4×. A full 150-frame slingshot comes to about
3 minutes here against about 25 minutes in Node: that figure is extrapolated from two frames, not measured.
The one patch pixel comes from a one-ulp difference between `libm` and V8 in an elementary function.

## Closed forms (`exact`, `check`)

`Exact` gives, for an eye at isotropic distance D, the closed-form sweep to infinity of the ray seen at θ
(`grkit-match::gr_view` or `Patch::view`), the disc's edge (GR: the surface's grazing ray if the surface is
outside 3m, else the photon sphere's critical ray, which for an eye inside 3m puts the edge past 90°; NaN for an eye
at or inside the horizon or surface; patch: `b = R + 2m`), and the primary ray from any static point
to the eye (`Schwarzschild::image`, `Patch::image`): the angle it is seen at and its light time.

`SweepTable` tabulates the sweep against θ for drawing: cubic Lagrange in a stretched variable, `s²` from just
past a surface edge, logarithmic from a photon sphere (the sweep goes like −ln(θ − θ_c)). `--sky=pixel` uses a
4096-interval table per frame for every pixel's sky direction; `--sky=exact` takes each row's far direction from
the closed form instead of RK4 to σ = 10⁶.

### Error bounds (tested)

| sweep table, max error (rad) | 256 | 1024 | 4096 intervals |
|---|---|---|---|
| fan star, GR | 2.1e-8 | 5.7e-11 | 3.2e-12 |
| fan star, patch | 1.3e-8 | 3.5e-11 | 7.9e-12 |
| slingshot at periapsis, GR | 1.5e-7 | 3.3e-10 | 1.2e-11 |
| hole, D = 20m, GR (θ − θ_c ≥ 1e-6) | 3.7e-5 | 2.1e-7 | 9.2e-10 |
| hole, D = 5m, GR (θ − θ_c ≥ 1e-6) | 6.3e-5 | 4.1e-7 | 1.8e-9 |

Below θ − θ_c ≈ 1e-6 a hole's table is limited by the closed form's own f64 conditioning: a one-ulp change in θ
moves the sweep by about θ ε / (θ − θ_c). The tests assert under 1e-9 rad for a star at 1024 intervals and for a
hole at 4096, a cubic convergence rate, and the conditioning limit near the critical ray.

`grkit-render check` measures the Node renderers' RK4 tables against the closed forms (100 rows each, nodes
re-traced in f64):

| scene | model | edge, RK4 − exact (rad) | far direction max (rad) | node angle max (rad) | node light time max (m) |
|---|---|---|---|---|---|
| fan | GR | 2.9e-9 | 5.8e-9 | 9.2e-13 | 1.0e-5 |
| orbit | GR | 8.6e-9 | 1.4e-9 | 1.3e-12 | 1.2e-4 |
| slingshot, D = 14.33 | GR | 3.1e-8 | 4.0e-10 | 8.9e-11 | 1.0e-3 |
| fan | patch | 3.9e-9 | 5.1e-9 | 7.9e-13 | 8.6e-6 |
| orbit | patch | 8.7e-9 | 4.8e-10 | 1.3e-12 | 5.4e-5 |
| slingshot, D = 14.33 | patch | 2.9e-8 | 2.7e-10 | 5.5e-11 | 4.2e-4 |

Node angles and far directions agree to 1e-8 rad or better, far below a pixel (2.6e-4 rad at 4K and 60°).
The trapezoid light time is the loosest: up to 1 light-metre against path lengths of hundreds at periapsis,
from the node spacing, which is ample for drawing pulses but is why these tables never decide arrivals.
Switching the sky to the closed forms changes fan colours by at most 1.4e-5.

## Kerr camera (`kerr`)

A camera at Boyer–Lindquist `(r, θ)` around a unit-mass hole of spin `a` (any inclination), one null geodesic
per (sub)pixel, the sky remapped through it. Drawing only: nothing here decides arrival.

- **Frame.** The camera's frame is the local ZAMO frame `(e_r, e_θ, e_φ)`; unboosted it looks at the hole
  (`−e_r`), `−e_θ` up. `--beta` gives the camera's velocity relative to the ZAMO; the pixel direction is carried
  to the ZAMO frame by SRKit's exact aberration (`srkit_core::kinematics::aberrate`).
- **Method: Mino-time closed forms, not ODE integration.** With `λ = L/E`, `η = Q/E²`, the radial Mino time
  to infinity is Carlson's four-factor `2 R_F(U₁₂², U₁₃², U₁₄²)` over the roots of
  `R(r) = r⁴ + (a² − η − λ²) r² + 2(η + (λ − a)²) r − a²η` (one uniform formula for real roots and complex pairs;
  it carries the logarithmic divergence at the photon shell exactly). The polar motion is inverted with Jacobi
  `cn` (or `dn` for vortical rays, `η < 0`), so the final `θ` costs the same at every winding number. The polar
  part of `φ` is a Legendre `Π` written with a positive characteristic (shift `χ = ψ − K`), so nothing cancels
  for rays that pass near the axis; `λ = 0` rays add `π` per axis crossing. The radial part of `φ` is
  `f(r_c) G + ∫ (f(r) − f(r_c))/√R` with the near-double root `r_c` subtracted analytically, leaving a bounded
  integrand. That is singular only at the other roots of `R` and at the horizons, so 16-node Gauss–Legendre panels
  sized from those points (`quad::reach`) integrate it to rounding: three panels for most rays, nine at most.
  Why not adaptive f64 integration: its cost grows with the ring order and its error accumulates along the
  orbit; the closed forms cost the same for a direct ray and a fifth-order ring, and every piece has a reference
  to test against.
- **Ring order** is the number of polar half-oscillations, `⌊κ G / 2K⌋` (at `a = 0` exactly `⌊sweep/π⌋`):
  0 outside the Einstein ring, 1 inside it, 2 and up the photon rings. `--max-order=N` is the bounce limit: rays
  above it are painted black (the order map stores −2). Cost does not depend on it.
- **Output.** `NF = 4` floats per pixel: sky rgb averaged over `--ss × --ss` subpixels, and the centre ray's
  order (−1 captured). `--ppm` writes a tone-mapped preview. The sky is the fan renderer's star field.
- **Shift and brightness.** Any of `--shade`, `--frame`, `--disc`, `--exposure`, `--gppm` switches to the shaded
  camera (`kerr::shade`): per-pixel `g`, a thin Keplerian disc, brightness by Liouville. See "Redshift and
  brightness" below. Without them the output is exactly as before.
- **Not modelled.** Light travel time (it diverges at infinity and the sky remap does not need it). SIMD and GPU
  came later: see "SIMD (18 Dec 2026)" and "GPU" below.

### Error bounds (tested)

| check | reference | worst |
|---|---|---|
| `R_F`, complex `R_F`, `R_J`, `F`, `Π`, `sn cn dn` | mpmath at 40 digits (`oracle/kerr_ell_ref.py`) | 6e-16 relative; `Π(w)` 1e-12 for `m` within 1e-10 of 1 (rays hugging the equatorial plane) |
| Mino time, final `cos θ`, both parts of `φ` | mpmath quadrature + Taylor ODE, no elliptic functions (`oracle/kerr_ray_oracle.py`), 99 rays: 87 escaping (13 on or near the axis, 5 vortical, near-critical down to 1e-10 off the edge), 11 captured, `a` = 0.1–0.998 | beyond each ray's own f64 conditioning: `G` 3e-15 relative, `cos θ` 1.8e-15, `φ` radial 1e-16, `φ` polar 4.4e-15 |
| sky direction, `a = 0` | `exact::Exact` (GRKit Schwarzschild closed form), 9216 pixel rays at r = 6, 20, 200 | 2.3e-11 rad; captured set identical |
| shadow edge | Bardeen critical curve from `grkit-metric`, 792 points, a = 0.5–0.998, r = 8–1000, θ = 17°–90° | 1.2e-15 relative |
| sky direction | `grkit-metric` Dormand–Prince Mino integrator (independent code), 53 rays | 1.2e-10 rad (the integrator's tolerance) |
| boosted camera | aberration law `tan(θ′/2) = e^(−φ) tan(θ/2)` on the shadow edge, β = 0.3–0.9 | 2e-16 rad |

Near the photon shell a pixel's own f64 rounding is amplified by `e^(γ n)` per order (γ = π at a = 0), so f64
pixel rays resolve orders up to about 11 (inferred, not tested); a ring that thin is far below a pixel at any
practical resolution.

### Timing

1024×1024, `--ss=1`, a = 0.9, r = 30, θ = 80°, fov 40°, 4-core Xeon at 2.1 GHz, release build (measured):

| threads | time | speed-up |
|---|---|---|
| 1 | 4.49 s | 1.0× |
| 2 | 2.03 s | 2.2× |
| 3 | 1.65 s | 2.7× |
| 4 | 1.17 s | 3.85× |

About 4.3 µs per ray on one thread, 213 integrand evaluations per ray on average; the order cap does not change
the cost (cap 1: 1.23 s). `a = 0` needs no quadrature (0.44 s); a = 0.998, r = 15, θ = 88°, fov 90° takes 1.19 s.
Per ray the cost grows slowly with order, because the radial quadrature has to resolve the near-double root
(`examples/kerr_cost.rs`, one thread): about 2.3–3.4 µs for a direct ray, 4–6 µs at order 1, 7–9 µs at order 3,
9–14 µs at order 10, 1e-12 off the shadow edge. Ray count scales with `ss²`.

### SIMD (18 Dec 2026)

A profile (callgrind, one thread, a = 0.9) put about 60 % of a frame's instructions in the radial-`φ` remainder
quadrature and about 2 % in the Jacobi functions. The Gauss–Kronrod panel is now evaluated a whole panel at a time
(then `quad::integrate_batch`, 16 lanes in plain lane loops that the compiler puts in SIMD registers; SSE2 on x86-64,
NEON on Apple silicon), with every lane doing exactly the scalar arithmetic in the scalar order, so nothing changes:
`tests/kerr_simd.rs` checks the batched and scalar quadratures bit for bit on more than 20 000 rays (five spins,
four cameras, rays bisected onto the shadow edge), and whole frames were compared byte for byte. The adaptive
stack is a fixed array, and the Carlson stopping constants are constants (checked bit for bit against `libm::pow`).

1024², a = 0.9, r = 30, θ = 80°, fov 40° (cloud Xeon at 2.3 GHz, a different machine from the table above;
two runs each, about ±3 %):

| threads | before | after | speed-up |
|---|---|---|---|
| 1 | 3.37 s | 2.46 s | 1.37× |
| 4 | 0.90 s | 0.62 s | 1.45× |

The remaining cost was still mostly the quadrature (about 190 integrand evaluations per ray).

### Panels from the singularities (23 Dec 2026)

The adaptive rule spent those evaluations on finding out where the integrand is sharp, which the roots of `R` and the
horizons already say. With panels sized from them a ray that reaches the sky takes 48 evaluations as a rule, where the
adaptive rule took 219 to 336 (`a = 0.9`, `r = 30`; `a = 0.998`, `r = 12`; `a = 0.5`, `r = 300`), and 144 at most in
20 000 random rays, up to 1e-12 off the shadow's edge (`tests/kerr_simd.rs`, against panels cut in four). A frame of
those views takes about half the time. The Jacobi functions come from Bulirsch's form of the Landen transformation, with no
arcsines, which also takes the error of `Π` for `m` near 1 from 1e-12 to 1e-15.

The Schwarzschild renderers (`fan`, `orbit`, `sling`) were left as they are. Their pixel loops are gathers (beam
grid cells, per-beam nearest matches, the hashed star sky) and their table builds are RK4 ray integrations, neither
of which maps onto SIMD lanes, and they are byte-identical to the Node renders, which is worth more than a guessed
gain (judged from the profile and the code, not tried).

## GPU

`crates/grkit-render-gpu` (outside the workspace): the Kerr rays in WGSL, `f32`, checked ray by ray against this
renderer. See its README for the measured error.

## Redshift and brightness (`shift`, `kerr::shade`, `kerr::disc`)

### Derivation

Kerr, Boyer–Lindquist, `M = 1`, `Σ = r² + a² cos²θ`, `Δ = r² − 2r + a²`, `A = (r² + a²)² − a²Δ sin²θ`. The ZAMO has
lapse `α = √(ΣΔ/A)`, frame-dragging rate `ω = 2ar/A`, and circumferential radius `ϖ = √(A/Σ) sin θ`.

1. **The ratio.** A photon's frequency measured by an observer of 4-velocity `u` is `ν = −p·u`, so between
   emitter and observer `g = ν_obs/ν_emit = (p·u_obs)/(p·u_emit)`. The metric is stationary and axisymmetric, so
   `E = −p_t` and `L = p_φ` are conserved along the ray; only `λ = L/E` enters (the Carter constant does not, for
   the observers below).
2. **Stationary observers.** `u = uᵗ(∂_t + Ω ∂_φ)`, `(uᵗ)⁻² = α² − ϖ²(Ω − ω)²`, so `−p·u = E uᵗ (1 − Ωλ)`. Hence
   between two stationary observers `g = uᵗ_obs(1 − Ω_obs λ) / [uᵗ_em(1 − Ω_em λ)]`. Cases:
   - ZAMO: `Ω = ω`, `uᵗ = 1/α`. Static: `Ω = 0`, `uᵗ = 1/√(−g_tt)` (outside the ergosurface only).
   - Background sky at infinity: `Ω = 0`, `uᵗ = 1`.
   - Disc emitter, Keplerian (signed `a`: prograde for `a ≥ 0`, retrograde for `a < 0`, ISCO likewise): `Ω = 1/(r^{3/2} + a)`, `uᵗ = (r^{3/2} + a)/[r^{3/4}√(r^{3/2} − 3r^{1/2} + 2a)]`
     (Bardeen, Press & Teukolsky 1972), inside out to the ISCO.
3. **Moving camera.** The camera moves at `β` relative to a reference frame (ZAMO or static). Its local physics
   is SR, so its pixel direction is aberrated and its frequency Doppler-shifted by SRKit
   (`srkit_core::kinematics::{aberrate, doppler_factor}`). For the static reference the two boosts
   (camera → static → ZAMO, with `v_static = −ωϖ/α` along `e_φ`) are applied in sequence, which keeps the Wigner
   rotation. Then `g = D · (1 − ωλ)/α / [uᵗ_em(1 − Ω_em λ)]`, where `D` is the product of SRKit's factors and
   `(1 − ωλ)/α` is the ZAMO's `−p·u/E`.
4. **Brightness.** `I_ν/ν³` is invariant along the ray (Liouville), so `I_obs(ν) = g³ I_em(ν/g)`. Integrating over
   ν, bolometric `I = g⁴ I_em`. For a blackbody, `g³ B_ν(ν/g; T) = B_ν(ν; gT)`: the observer sees a blackbody at
   `gT`, colour and brightness together.
5. **Disc temperature.** Novikov–Thorne flux in Page & Thorne's closed form, `F ∝ 3/(8π x⁴(x³ − 3x + 2a))·[…]`,
   `x = √r`, zero torque at the ISCO; `T ∝ F^{1/4}`, scaled so its peak is `TPEAK_K`. Thin, opaque, in the
   equatorial plane, every crossing that lands between `RIN` and `ROUT` counts (first one in Mino time wins).
   Crossings come in closed form: `u = cos θ` vanishes at `ψ = (2j + 1)K` of the Jacobi `cn` argument, and the
   radius at that Mino time is the inverse of the Carlson radial time, found by Newton in `1/r` inside a
   bisection bracket. Camera outside `r = 4` only (so it sits beyond every photon orbit's turning point).

### Conventions

- `g > 1` is a blueshift. The sky's own stars are blackbodies (`T = 3000·10^{1−t}` K over their colour index,
  band at 5000 K); with `--shade=blackbody` each is drawn at `gT`, normalised to its own rest luminance, so a
  star keeps its brightness at `g = 1`. Stars are patches of sky drawn per direction, so a star's bolometric surface
  brightness goes as `g⁴` and its summed flux, for a moving camera, as `D²` once aberration shrinks its patch (the point-source
  law), with no extra rule; lensing magnification enters the same way. `--shade=bolometric` multiplies rest colours by `g⁴`; `--shade=none` gives
  rest colours. Default frame ZAMO, default shade blackbody, default disc peak 10 000 K.
- Colour: CIE 1931 2° matching functions (Wyman, Sloan & Shirley 2013 multi-lobe fit) integrated over Planck's
  law at 1 nm, 360–830 nm, to XYZ, then linear sRGB (D65); tabulated in `ln T`, 100 K to 10⁷ K. Disc and sky are
  normalised by the luminance of a `TPEAK` blackbody and `--exposure`, then tone-mapped `1 − e^{−2x}` and
  sRGB-encoded for the preview. Physically meaningful in ratio only: the absolute scale is a display choice.
- Output with shading: `NFS = 6` floats per pixel: rgb, the centre ray's order (sky: polar half-oscillations;
  disc: equatorial crossings before the hit; −1 captured, −2 capped), `g`, and the emitting radius (0 for the sky). `--gppm` writes `log₂ g` as false colour (red blue-shifted,
  blue red-shifted, `--gspan` octaves to full saturation).
- **Schwarzschild renderers.** `orbit` and `sling` already store `kfac` (the camera's SR Doppler factor against
  the local static observer) and the sling stores `g_sky = 1/√g₀₀` and each laser's `√g₀₀` at its emitter; both
  are now tested (below). The sling's laser intensity is linear in the frequency factor, a Node drawing
  convention, not `g⁴`; it is left unchanged so the frames stay byte-identical to Node. The fan's eye is static,
  so its `g` is the constant `1/√g₀₀(eye)`. The patch model (a gravity patch to SR, not GR) has no gravitational
  shift of the sky. For a full Schwarzschild picture with shading, use `kerr 0 …` (tested equal to Schwarzschild
  below).

### Error bounds (tested)

| check | reference | worst |
|---|---|---|
| static camera, every sky pixel | `g = 1/√(−g_tt)` (Schwarzschild `1/√(1 − 2/r)` at a = 0), 2369 rays, a = 0–0.998, r = 2.5–1000, θ = 10°–90° | 6.4e-16 relative |
| moving camera far from the hole (r = 1e15) | `srkit_core::kinematics::doppler_factor` in the camera frame, no aberration step, 800 rays, β ≤ 0.95 | 3.8e-15 relative |
| moving static-frame camera | `doppler_factor / √(−g_tt)`, 330 rays, a = 0.3, 0.9, β ≤ 0.9 | 9.2e-16 relative |
| face-on disc | `1/(uᵗ_em α_obs)` with `uᵗ` from `grkit-metric`, 113 rings; a = 0 equals `√(1 − 3/r)/√(1 − 2/r_obs)` | 6.1e-16 relative |
| Keplerian `Ω`, `uᵗ`, `E`, `L`, ISCO | `grkit-metric` circular orbits (metric-only, dual numbers) | 4.6e-15 relative |
| disc crossings | `grkit-metric` Dormand–Prince Mino integrator, 63 rays (29 captured) | radius 5.7e-11, Mino time 7.4e-14 |
| Page–Thorne flux | its defining conservation-law integral, `E`, `L`, `Ω` and derivatives from `grkit-metric`, a = 0–0.998, r = 1.01–100 × r_isco | 1.1e-12 relative |
| Liouville | `g³B_ν(ν/g; T)` integrated in frequency vs the wavelength table at `gT`, and bolometric `g⁴` | 1e-5 (quadrature), 1e-6 |
| blackbody chromaticity | Planckian locus at 3000, 6500, 10 000 K | 1.0e-3 in x, y (the matching-function fit) |
| colour table | direct integration, 1000 K–100 000 K | 2e-5 in `Y`, 9e-5 of `Y` per channel |
| sling `Boost` | SRKit `doppler_factor` and `aberrate`, 2000 random boosts | 1e-13 |
| isotropic `1/√g₀₀` | areal `1/√(1 − 2M/r)` | 1e-11 near the horizon (the reference cancels) |

Inferred, not tested: Kerr disc images against published ray-traced pictures (the shape matches Luminet-style
images by eye); thick discs, disc self-occlusion by a flared edge, limb darkening and returning radiation are
not modelled. The disc is opaque from both sides.

### Timing

1024×1024, `--ss=1`, a = 0.9, r = 30, θ = 80°, fov 40°, 4 cores, with the batched quadrature, two runs each
(measured): unshaded 0.76–0.83 s, shaded sky 0.80 s, with a disc from the ISCO to 20 0.72 s (disc pixels skip the
trace to infinity). Shading costs about nothing next to the ray.

## Left out

The closed-form radial `φ`, a GPU run on real hardware, and redshift on the GPU path (the WGSL kernel returns sky
directions only).

## Merger demo (`merger`)

`cargo run --release -p grkit-render --example merger_movie -- <out_dir> [width] [height]` renders SXS:BBH:0305 from
40 M, each pixel traced backwards through one time-dependent metric: superposed Kerr–Schild holes on the 3.5PN orbit
(approximate), an approximate band across the merger, then exact Kerr for the remnant. It writes PPM frames and
`merger.json` (per-frame times, regime, separation and the (2,2) strain); the site's `media/merger.*` were made from it
with ffmpeg by `site/render-merger.sh`. See `docs/methods.md` section 9 for what each regime is.

### Speed (21 Dec 2026)

Tony asked for the merger render to be much faster so that a high-resolution version is practical. The frames did not
change: the fast path is checked bit for bit against the reference path (`render_reference`).

- Profile first (callgrind, one thread, one frame): about 45 % of the time was the superposed metric's arithmetic,
  about 30 % the orbit splines (two binary searches per hole per evaluation), about 20 % `sin`/`cos` of the orbital
  phase. The geodesic equations evaluated the metric five times per call: once in `f64` (for the inverse) and once
  per coordinate in `Dual` (for `∂_μ g`).
- `Jet4` (`grkit-metric`): forward mode along all four coordinates at once. Each derivative lane does exactly the
  arithmetic of `Dual<f64>` seeded along that coordinate, and the value does exactly that of `f64`, so one `Jet4`
  evaluation returns the same bits as the five (`tests/jet.rs`, and `tests/fast_paths.rs` in `grkit-methods` for the
  tabulated binary). `geodesic_rhs_jet` uses it; `Real::sin_cos` shares one `sin` and one `cos` call between the two
  results (same bits as the separate calls).
- `binary::locate`: the spline interval from an even-spacing guess, stepped to the same interval the binary search
  found (tested against it), found once per hole for both `r` and `Φ`.
- Threads: one rayon task per pixel instead of per row, so the slow rays next to the shadows spread across cores.
  Order does not change any pixel.
- `tests/merger_fast.rs` checks whole small frames in every regime bit for bit, steps included.

Measured on the 4-core cloud Xeon (rough, not a benchmark): 224×126 frames 7.2 → 1.8 s (inspiral), 37 → 9.0 s
(merger band, the slowest), 3.8 → 1.1 s (remnant); the whole 238-frame movie in 14.8 min, against the 40 min that
`site/render-merger.sh` noted. Checked bit for bit (`cmp` of the raw `f32` frames) on 7 frames at 224×126 and 20 at
112×63 across all regimes. `-C target-cpu=native` made it slower here (AVX-512 Xeon, 3.9 against 1.7 s on frame 0;
still bit-identical): leave it off. On Apple Silicon the default `aarch64` target already has NEON, which can run the
four `Jet4` lanes two at a time; that it does so, and the speed there, are inferred, not measured.

Where the time goes now: about half the remaining steps in the merger band are rays that hug a horizon until the
300 M age rule calls them captured (`steps/ray` and the captured share are printed by `merger_frames`). Making
those cheaper means changing when a ray is called captured, which changes pixels; that is Tony's call, not done.

`merger_frames` renders chosen frames (`fast` or `reference`), writes PPM and raw `f32` frames for `cmp`, and prints
the time and ray statistics of each. The GPU preview of the same rays is in `crates/grkit-render-gpu`
(`merger-gpu`).

## Sky maps for real-time flight (`merger_map`, 21 Dec 2026)

Tony asked for the merger to be flown around in real time (21 Dec 2026, "can we make the rendering in real time? so we
can build something similar to demo_GRKit_first_person where players can fly around the merging black hole?", then
"Start building both in your cloud"). The movie traces one ray per pixel per frame; a flight cannot. So a **sky map** is
traced once per event `(t, x)`: for each direction around the event's normal observer, how the backward ray ended
(captured or sky), the sky direction and `g = ν_obs / ν_emit` for a sky at rest. Looking around and changing speed at
that event need no new rays: a rotation picks other directions, and a boost is an exact Lorentz aberration and Doppler
factor of the map (the browser's shader, `crates/grkit-render-gpu/src/merger_view.wgsl`). Only moving through spacetime
needs a new map.

- **Observer.** The normal (Eulerian) observer of the `t = const` slice, `n^μ = −g^{μν} ∂_ν t / √(−g^{tt})`, with a
  spatial triad by Gram–Schmidt from `∂_x, ∂_y, ∂_z`. It exists wherever the slice is spacelike, which in Kerr–Schild
  slicing is everywhere outside the holes; the static observer the movie uses fails in an ergoregion. Tested
  orthonormal and normal to the slice in every regime (`tests/merger_map.rs`).
- **Directions.** A coarse cube (`6 res²`, faces as `cube_dir`) and a finer gnomonic inset (`Inset`) centred on the
  binary's centre of mass, covering 14 M around it (`atan(14 M / distance)`, 19.3° from 40 M). Away from the binary the
  deflection field is smooth and the shader interpolates directions between texels; the inset resolves the shadows and
  rings.
- **Settings.** `Tracing::REFERENCE` is the movie's (rtol 1e-6, capture at 1.08 √(r₊² + a²) or 300 M of age) and stays
  the reference. `Tracing::PREVIEW` is the real-time preview's: rtol 1e-4 and a "hug" rule, captured once older than
  80 M and within 2 √(r₊² + a²) of a hole. Both change pixels next to the shadows. The movie (`render`,
  `render_reference`) is unchanged.
- `merger_maps compare` measures the two against each other, `merger_maps rails` bakes reference maps along the movie
  camera's path, `merger_maps scene` writes the orbit tables for the browser and `merger_maps probe` the metric,
  tetrad and momenta at a few events for the browser's port of the metric to check itself against.

Measured on the 4-core cloud Xeon (rough), 64² cube at the movie camera (full sphere, so most rays leave quickly):

| frame (regime) | reference steps/ray (max) | preview steps/ray (max) | fate differs | angle median | p99 | max |
|---|---|---|---|---|---|---|
| 0 (inspiral) | 13.1 (401) | 10.5 (69) | 0 | 1.4e-5 | 2.1e-4 | 1.1e-2 |
| 180 (band) | 32.2 (938) | 12.8 (55) | 1 of 24 576 | 3.2e-5 | 5.4e-4 | 0.38 |
| 200 (band) | 28.9 (923) | 11.3 (52) | 0 | 7.3e-5 | 4.7e-4 | 1.5 |
| 237 (remnant) | 13.5 (76) | 10.4 (36) | 0 | 3.6e-5 | 3.9e-4 | 1.1e-2 |

Angles in radians over rays that reach the sky in both. The largest errors are single rays on the photon rings, where a
tiny change of the step sequence sends a ray round the hole once more or once less. On the movie camera's 224×126 view
at 112×63 the preview changed 0.2–2.6 % of pixels by 8 or more levels of 255 (the hug rule alone at most 0.04 %).

Rails: 80 reference maps (every third movie frame), 48² cube and 192² inset over ±19.3°, 50 688 rays each, 4.05 M
rays in 497 s (8 150 rays/s, 60 steps a ray: the inset looks straight at the holes).
