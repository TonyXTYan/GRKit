# Session notes: SIMD and GPU for the Kerr renderer (18 Dec 2026)

Branch `claude/render-simd-gpu-2026-12-18`. Cloud container, Intel Xeon 2.3 GHz, 4 cores; Mesa llvmpipe
(LLVM 20) installed for Vulkan. Timings noisy, about ±3 %.

## Profile (callgrind, 96², one thread, a = 0.9, r = 20, θ = 85°)
Instructions 291 M before, 163 M after. Before: radial-φ integrand and its GK15 loop about 60 %; `pow` 4 %;
Carlson `rf`/`rj` about 4 %; Jacobi `sncndn` about 1 %.

## What was tried
- Batched GK15 panel (`quad::integrate_batch`, `Remainder::g_batch`): 16 lanes, centre in lane 0, pairs in
  lanes 1–14, lane 15 padding. Same accumulation order as the scalar `gk`. Adaptive stack moved to a fixed array
  (same LIFO order, depth bound 40 + 2).
- `ell::RF_Q`, `RJ_Q` as bit patterns of `libm::pow(3R, −1/6)` and `libm::pow(R/4, −1/6)`.
- `Quad::{Batch, Scalar}` and `trace_with` keep the scalar path as a reference.
- Checks: `tests/kerr_simd.rs`; `cmp` of PPM frames at 512² (4 threads), 256² (1 thread), 1024² r = 30 θ = 80;
  same with `RUSTFLAGS="-C target-cpu=native"`.
- GPU: `crates/grkit-render-gpu`, WGSL port; deviations from the f64 code listed in its README. Compiled and ran
  first time on llvmpipe; the error battery is in the README and in `results/2026-12-18-render-simd-gpu.md`.

## Not done
Real GPU run, boosted camera on the GPU, closed-form radial φ, SIMD for the Schwarzschild renderers.
