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

## White hole and warp bubble (`exotic-gpu`, 25 Dec 2026)

`src/exotic.wgsl` steps the rays of [`grkit-exotic`](../grkit-exotic/README.md) in `f32`: the planar path round a white hole, charged or not, and ray optics through a warp
bubble, with the steps of its `f64` lanes. The momentum of a ray through the bubble is kept at length 1 and the logarithm of what is taken off gives the shift, because it can grow past what
`f32` holds. Directions come from the CPU in `f64`, colours are mixed there.

```
cargo run --release --bin exotic-gpu -- 1920 1080 [--ppm=DIR]
```

prints each scene's time and its difference from the `f64` engines. On llvmpipe no ray ended on something else than in `f64`, and the median error was 2e-8 to 5e-7 rad; tables and caveats in
[docs/exotic-views.md](../../docs/exotic-views.md). Not run on a real GPU.

## Merger rays (`merger-gpu`, 21 Dec 2026)

A port of `grkit_render::merger`'s backward rays to WGSL `f32` (`src/merger.wgsl`): the superposed boosted
Kerr–Schild pair on its tabulated orbits, the blend into the remnant, the remnant, with first derivatives by
four-lane forward mode (as `Jet4` on the CPU), the same Dormand–Prince 5(4) stepper, tolerances and stopping rules
(capture at 1.08 √(r₊² + a²), 300 M of age, sky at r = 150). Initial momenta (the `f64` camera tetrad) and colouring
stay on the CPU, so the two frames differ only through the rays.

```
cargo run --release --bin merger-gpu -- 224 126 0,80,150,190,200,210,237 [--rtol=1e-6] [--out=DIR]
```

Changes forced by `f32`:

| CPU `f64` | GPU `f32` | why |
|---|---|---|
| absolute times and orbital phases | times relative to the camera time, phases less whole turns, both taken off in `f64` before rounding | `f32` cannot hold t ≈ 3800 M or a phase of hundreds of radians to the precision a ray needs |
| momentum left as it grows | rescaled (`p → p/s`, steps × s) when it passes 1e4 | rays hugging a horizon backwards are blueshifted without bound and overflow `f32` (they did: every captured ray in the merger band failed before this) |
| `sin`, `cos` of any phase | phase reduced to [−π, π] first | WGSL specifies them only there |
| the remnant's metric blended as `g₁ + w (g₂ − g₁)` | `η + (1 − w) Σ_pair + w Σ_remnant` | the same metric, one subtraction fewer |

Measured on llvmpipe (Mesa 25.2, the container's only adapter; probably more accurate than a real GPU, see above),
224×126, against the `f64` CPU frames; angles in radians over rays that reach the sky on both sides:

| frame (regime) | fate differs | angle median | p99 | p99.9 | max | pixels ≥ 1 level | ≥ 8 levels |
|---|---|---|---|---|---|---|---|
| 0 (inspiral) | 0 | 2.4e-6 | 1.8e-5 | 2.4e-4 | 2.5e-3 | 1.8 % | 0 |
| 80 (inspiral) | 0 | 2.4e-6 | 1.8e-5 | 2.3e-4 | 3.4e-2 | 1.6 % | 0 |
| 150 (band) | 3 | 2.7e-5 | 1.6e-3 | 1.6e-2 | 1.9 | 9.0 % | 82 |
| 190 (band, slowest) | 2 | 4.7e-5 | 2.3e-3 | 4.5e-2 | 1.3 | 11.2 % | 107 |
| 200 (band) | 1 | 3.0e-5 | 1.2e-3 | 2.0e-2 | 0.59 | 9.2 % | 69 |
| 210 (remnant, rays reach the band) | 0 | 7.4e-6 | 2.8e-4 | 2.4e-3 | 0.14 | 4.1 % | 10 |
| 237 (remnant) | 0 | 1.1e-5 | 7.5e-5 | 9.2e-5 | 2.4e-3 | 4.4 % | 0 |

Of 28 224 rays per frame. The band is worst: rays there circle the close pair for up to 300 M, and `f32` loses track
of the photon-ring rays (each loop multiplies an error). Side by side the frames look the same at this size; the
differences sit on the rings next to the shadows and on star edges. Reading: fine for previews, framing and
timing; a final render stays `f64` on the CPU. On a real GPU (Metal fast math) the error is expected to be larger
(inferred); run `merger-gpu` on the Mac to measure it. llvmpipe's timings (2.9 against 6.0 s on frame 150) say
nothing about a real GPU.

## Sky maps and views for real-time flight (`merger-map-gpu`, `merger-view-gpu`, `merger-replay-gpu`, 21 Dec 2026)

The same kernel traces sky maps (`grkit_render::merger_map`) for the browser's real-time merger flight. It gained the
preview's "hug" capture rule (`hug_age`, `hug_scale`: off by default, so `merger-gpu` is unchanged) and a sixth binding,
`g = ν_obs / ν_emit` for a sky at rest where the ray ended, with the affine rescalings undone. That makes five storage
buffers, so the device asks for WebGPU's default limit of 8 (wgpu's downlevel default is 4).

`src/merger_view.wgsl` turns maps into a picture for an observer at the map's event with any orientation and any
velocity `β` relative to the normal observer: each view direction's photon `k' = (1, −d)` is boosted into the normal
frame, the map is read there (inset first, else cube; bilinear over four texels, captured texels black, directions
interpolated where the four agree within 3 texel spacings and colours blended where they do not), and the colour is
shifted by the observer's Doppler factor `1/k⁰` on top of the map's `g` (red/blue tilt keeping luminance, then `g⁴`, as
demo_GRKit_first_person's `rays.glsl`). Two maps can be blended by colour (rails).

```
cargo run --release --bin merger-map-gpu -- 64 0,100,180,200,210,237            # GPU maps against f64 maps
cargo run --release --bin merger-view-gpu -- 320 180 0,180,210 [--beta=x,y,z] [--out=DIR]
cargo run --release --bin merger-replay-gpu -- trace|view DIR                     # a page's own inputs (see below)
```

Measured on llvmpipe (Mesa 25.2 on 4 cloud cores, a CPU, not a GPU) at the movie camera, preview settings:

- **Maps, 64² cube** against the `f64` reference: 0 rays of 24 576 end differently at frames 0, 100, 180, 200, 210,
  237; direction error median 1.2e-5 to 7.6e-5 rad, p99 1.7e-4 to 5.3e-4; within the `f64` preview's own spread from
  the reference (the error is the tolerance, not `f32`). 110k–280k rays/s.
- **Map plus view against the `f64` direct reference** (one reference ray per pixel, same colouring), 48² cube and
  192² inset (50 688 rays), 60° field: 3.1–4.2 % of pixels off by 8 or more levels of 255 and 0.8–1.3 % by 32 or more at
  1280×720 (frames 0 and 180); at 320×180, 1.4 % and 4.1 % at frame 180 moving at 0.47 c and 0.5 c. The differences are
  map resolution: the shadow edges and the finest ring structure, which the inset samples at 0.2° per texel.
- **Timing on llvmpipe**: a 50 688-ray map in 0.45–0.64 s, a 1280×720 view in 57–82 ms. A real GPU's speed is not
  measured; Tony has not run it on his Mac yet.
- **The page's packing**: `merger-replay-gpu trace` runs uniforms, tables and momenta that the browser page built
  (demo_GRKit_first_person `tools/merger-replay.cjs`) through this kernel: 50 688 of 50 688 rays bit-identical to the
  same rays packed here, momenta within 6e-8 (`f32` rounding). `merger-replay-gpu view` renders a page-built view from
  the page's decoded rails map: 8.5 % of pixels off by 8 or more levels against the `f64` direct reference at
  320×180 and 40° moving at 0.3 c (pixels finer than the inset's texels there).
