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
| orbit GR 640×400 | 27.1 s | 12.8 s | 3.9 s | identical (.bin; .json equal as data) |
| orbit patch 640×400 | not timed | | 3.9 s | identical |
| slingshot GR 640×400, frames 75–76 | 5.3 s setup + about 10 s a frame | 12.5 s | 3.9 s (1.4 s setup + 1.2 s a frame) | identical .bin and .map |

So the port alone is about 2.2× and four threads add about 3.4×. A full 150-frame slingshot comes to about
3 minutes here against about 25 minutes in Node: that figure is extrapolated from two frames, not measured.
The one patch pixel comes from a one-ulp difference between `libm` and V8 in an elementary function.

## Closed forms (`exact`, `check`)

`Exact` gives, for an eye at isotropic distance D, the closed-form sweep to infinity of the ray seen at θ
(`grkit-match::gr_view` or `Patch::view`), the disc's edge (GR: the surface's grazing ray if the surface is
outside 3m, else the photon sphere's critical ray; patch: `b = R + 2m`), and the primary ray from any static point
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
  integrand for adaptive Gauss–Kronrod (7–15) at `1e-13`.
  Why not adaptive f64 integration: its cost grows with the ring order and its error accumulates along the
  orbit; the closed forms cost the same for a direct ray and a fifth-order ring, and every piece has a reference
  to test against.
- **Ring order** is the number of polar half-oscillations, `⌊κ G / 2K⌋` (at `a = 0` exactly `⌊sweep/π⌋`):
  0 outside the Einstein ring, 1 inside it, 2 and up the photon rings. `--max-order=N` is the bounce limit: rays
  above it are painted black (the order map stores −2). Cost does not depend on it.
- **Output.** `NF = 4` floats per pixel: sky rgb averaged over `--ss × --ss` subpixels, and the centre ray's
  order (−1 captured). `--ppm` writes a tone-mapped preview. The sky is the fan renderer's star field.
- **Not modelled.** Frequency shift and intensity (`g` factor), light travel time (it diverges at infinity and
  the sky remap does not need it), emission from matter. SIMD and GPU are left out on purpose.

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
(`quad::integrate_batch`, 16 lanes in plain lane loops that the compiler puts in SIMD registers; SSE2 on x86-64,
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

The remaining cost is still mostly the quadrature (about 190 integrand evaluations per ray). A closed form for the
radial `φ` (Legendre `Π` of the radial quartic, as for the polar part) would remove it; not done.

The Schwarzschild renderers (`fan`, `orbit`, `sling`) were left as they are. Their pixel loops are gathers (beam
grid cells, per-beam nearest matches, the hashed star sky) and their table builds are RK4 ray integrations, neither
of which maps onto SIMD lanes, and they are byte-identical to the Node renders, which is worth more than a guessed
gain (judged from the profile and the code, not tried).

## GPU

`crates/grkit-render-gpu` (outside the workspace): the Kerr rays in WGSL, `f32`, checked ray by ray against this
renderer. See its README for the measured error.

## Left out

Redshift and intensity (a separate task), the closed-form radial `φ`, and a GPU run on real hardware.
