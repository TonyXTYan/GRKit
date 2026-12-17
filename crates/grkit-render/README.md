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

## Left out

SIMD, GPU and Kerr, by design for this step. Per-pixel GPU tracing pays most for Kerr, where the planar
symmetry is gone.
