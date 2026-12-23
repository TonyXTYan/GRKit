# 17 Dec 2026: grkit-render

- Brief: tabulate by symmetry, port the renderers to Rust with threads, check pixel by pixel and benchmark.
  SIMD, GPU and Kerr left out on purpose.
- Profiled the Node renderers: per-pixel beam search 75–90% of a frame, row tracing most of the rest. They
  already used one planar ray table per frame.
- Ported fan, orbit, slingshot; matched V8 hypot, fdlibm, f32 storage, operation order, the LCG and map order
  until the bytes matched.
- Added `exact` (closed-form sweep, edge, light time), `SweepTable`, `check`, `--sky=exact|pixel`.
- Lesson: `f64::min`/`max` swallow NaN where JS keeps it; `clamp` keeps it. A sweep table must not start at
  the exact edge (f64 can land on the capture side) or end past π.
