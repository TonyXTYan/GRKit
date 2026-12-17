# grkit-render: the demo's lens renderers in Rust, and closed-form drawing tables

Date: 17 Dec 2026. Status: settled (built and tested on `claude/render-2026-12-17`). Details:
`crates/grkit-render/README.md`.

- Tony asked (17 Dec 2026): "do you think we should write a faster renderer? GPU? SIMD? multithread?", then
  "Start 1 and 2" (1: tabulate by symmetry; 2: Rust with threads).
- The Node renderers already traced one planar ray table per frame; the cost was the per-pixel beam search and
  the row tracing. The port runs both on rayon.
- Byte-identical to Node for fan GR, orbit GR and patch, slingshot GR frames 75–76; fan patch differs in one
  pixel by one f32 ulp (libm vs V8). Pinned by `tests/node_frames.rs`.
- Measured, 4-core cloud box: fan GR 12.0 s → 1.5 s, orbit GR 27.1 s → 3.9 s; port alone about 2.2×,
  threads about 3.4×. Full slingshot about 3 min vs 25 min (extrapolated).
- Closed-form sweep tables: under 1e-9 rad at 4096 intervals including holes down to θ − θ_c = 1e-6; below that
  the closed form's own f64 conditioning limits both. RK4 rows agree with the closed forms to 1e-8 rad in angle;
  trapezoid light time up to 1 light-metre at periapsis, so tables stay drawing-only.
- Not done: SIMD, GPU, Kerr.
