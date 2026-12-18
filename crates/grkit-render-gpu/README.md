# grkit-render-gpu

Kerr pixel rays on the GPU: a WGSL compute port, in `f32`, of the closed forms in `grkit-render`'s Kerr camera
(`crates/grkit-render/src/kerr`). Each GPU invocation traces one (sub)pixel ray and returns the unit sky
direction and the image order (or captured). Colouring, subpixel averaging and the order cap stay on the CPU
and reuse `grkit_render::fan::Sky`, so a GPU frame and a CPU frame differ only through the rays.

The `f64` CPU renderer is the oracle. `kerr-gpu` renders a frame both ways and compares them ray by ray and
pixel by pixel:

```
cargo run --release --bin kerr-gpu -- 0.9 20 85 1024 1024 --fov=40 [--ss=3] [--ppm=gpu.ppm --ppm-cpu=cpu.ppm]
```

It prints the adapter, both timings, how many rays differ in fate (captured or not) or in image order, the
angle between the GPU and CPU sky directions (median, 99th and 99.9th percentile, maximum; and per order), and
how many 8-bit preview pixels differ.

Drawing only. Nothing here decides arrival; the exact integer clocks and the `f64` renderer stay the reference.

## Not in the workspace, not in CI

The crate is excluded from the GRKit workspace (its own `[workspace]` and `Cargo.lock`): wgpu is a heavy build
and the private repo's CI has no GPU, so Actions minutes are not spent on it. Build and run it locally.

## The port

Line by line from the `f64` code (Carlson `R_F` real and complex, `R_J`, `R_C`; Jacobi `sn cn dn` by descending
Landen; `F` and `Π`; Ferrari roots with Newton polish; the root-subtracted Gauss–Kronrod remainder of radial
`φ`; the cn/dn polar solution), with these changes, all forced by `f32`:

| `f64` code | WGSL `f32` | why |
|---|---|---|
| Carlson stopping constants from `r = 2⁻⁵³` | `r = 2⁻²⁴` | the unit roundoff of `f32` |
| Landen stops at `c ≤ 1e-16 a` | `1e-7 a` | same |
| biquadratic test `|B| ≤ 1e-14 …` | `1e-6 …` | same |
| radial turning-point slack `1e-12 r_o` | `1e-6 r_o` | same |
| remainder quadrature `tol 1e-13`, depth 40 | `tol 1e-6`, depth 24, at most 512 panels | `f32` cannot reach `1e-13`; the caps stop bisection on rounding noise |
| guards `1e-300` | `1e-30` | `f32` range |
| `asin` argument in the Landen recursion | clamped to `[−1, 1]` | `f32` rounding can step past 1 |
| `sin φ`, `cos φ` of the final azimuth | `φ` first reduced to `[−π, π]` | WGSL specifies `sin` and `cos` only there |
| recursion `roots(A, 0, C)` | a flag | WGSL has no recursion |

Unboosted cameras only (`beta = 0`); the boost would be a few lines (`srkit_core::kinematics::aberrate`) but has
not been ported or tested.

## Measured error against the `f64` oracle

Measured on 18 Dec 2026 on **llvmpipe** (Mesa's Vulkan on the CPU, LLVM 20, 256-bit), the only adapter in the
cloud container. Its `f32` arithmetic and elementary functions are LLVM's and are probably more accurate than a
real GPU's (WGSL only promises `sin`/`cos` to `2⁻¹¹` absolute on `[−π, π]`, and Metal compiles with fast math
by default). So these are a lower bound for a real GPU, not a measurement of one. Run `kerr-gpu` on the Mac to
get the Metal numbers.

These figures predate the 18 Dec fixes to vortical and axis-crossing rays (f535bf7) and to the Landen descent
(70f3fd1), which the WGSL port also took; the table was not re-run. On outward-looking frames those fixes took
the 99.9th percentile from 0.43 to 1e-4 rad (`.ai/memory/results/2026-12-18-antigravity-review.md`).

"Order" is the CPU renderer's `⌊κG/2K⌋`; for these cameras the direct image of the sky is mostly order 1.
Angles in radians, over rays where both sides agree on fate and order.

| camera (`a, r, θ`, size, fov) | rays | fate differs | order differs | angle median | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|
| 0.9, 20, 85°, 1024², 40° | 1 048 576 | 0 | 2 | 2.6e-6 | 1.5e-5 | 1.3e-4 | 2.2e-2 |
| 0.998, 20, 85°, 1024², 40° | 1 048 576 | 2 | 0 | 2.7e-6 | 1.8e-5 | 3.5e-4 | 1.7 |
| 0.9, 20, 17°, 1024², 40° | 1 048 576 | 0 | 0 | 3.2e-6 | 1.8e-5 | 1.0e-4 | 3.9e-2 |
| 0, 20, 85°, 512², 40° | 262 144 | 0 | 0 | 2.4e-6 | 1.3e-5 | 8.5e-5 | 2.0e-3 |
| −0.7, 6, 60°, 512², 90° | 262 144 | 0 | 0 | 3.5e-6 | 3.8e-5 | 4.3e-4 | 6.9e-3 |
| 0.9, 30, 80°, 512², ss = 3 | 2 359 296 | 0 | 2 | 2.4e-6 | 1.0e-5 | 4.5e-5 | 1.8e-1 |

By order (1024², a = 0.9, θ = 85°): orders 0–1 (the direct image) max 2.2e-5 rad; order 2 max 4.0e-4, p99
8.1e-5; order 3 and above max 2.2e-2, p99 6.0e-3. For scale, a star in the test sky is 1.6e-3 rad across.

Through the same colouring and the preview tone map: 0.7 % of pixels differ by one 8-bit level or more, 13–20
pixels per megapixel by 8 levels or more (the largest single difference, 91 levels, is one pixel at a = 0.998).
The errors sit where they are expected: on the high-order rings next to the shadow edge, where `f32` cannot
resolve how close a ray's constants are to the critical curve, and on star edges.

Reading: in `f32` the picture is right to well under a pixel except on the sub-pixel high-order rings, which a
1024² frame barely resolves anyway (each ring is about `e^{−π}` ≈ 1/23 as wide as the one outside it). Where a
ring order or a shadow-edge pixel must be right, use the `f64` CPU renderer.

## Timing

The llvmpipe timings (for example 0.19 s against 0.53 s for the `f64` CPU renderer at 1024², both on the same 4
cloud cores) say only that the `f32` kernel is cheap per ray; they say nothing about a real GPU. Not measured on
any GPU yet. Don't take any numbers seriously.
