# Merger render speed-up and GPU preview

Date: 21 Dec 2026. Status: CPU speed-up built, bit-identical, merged into `claude/dev`; GPU kernel built and measured
on a software adapter only, preview-grade, real-GPU error not measured. High-resolution render not run (Tony's
call). Details: `crates/grkit-render/README.md` ("Merger demo", "Speed") and `crates/grkit-render-gpu/README.md`
("Merger rays").

- Asked by Tony (21 Dec 2026, "can we make the rendering a lot faster? perhaps apple silicon SIMD? GPUs? so we can
  render a high resolution version next?"), under his rules that GPU/SIMD must not lose precision and the `f64`
  path stays the reference, decided by byte-identical checks.
- Profile (callgrind): ~45 % superposed-metric arithmetic, ~30 % orbit splines, ~20 % `sin`/`cos`; five metric
  evaluations per geodesic call.
- CPU: one four-lane forward-mode evaluation (`Jet4`) in place of one `f64` and four `Dual`, the spline interval found
  once per hole without binary search, `sin_cos` shared, one rayon task per pixel. Same bits by construction (lane by
  lane the same operations) and by test (`grkit-metric/tests/jet.rs`, `grkit-methods/tests/fast_paths.rs`,
  `grkit-render/tests/merger_fast.rs`), and by `cmp` on 27 whole frames. About 4× per frame; the 238-frame movie at
  224×126 in 14.8 min on 4 cloud cores (was about 40). Rough timings.
- `-C target-cpu=native` was 2.2× slower on the cloud AVX-512 Xeon (still bit-identical): not used. Apple Silicon:
  NEON is in the default target; speed there inferred, not measured.
- GPU: WGSL `f32` port (`merger.wgsl`) with relative times and phases, affine momentum rescaling against `f32`
  overflow near horizons, phase reduction for WGSL `sin`/`cos`. On llvmpipe at 224×126: fates differ on 0–3 rays of
  28 224; direction error median 2e-6 (inspiral) to 5e-5 rad (merger band), p99 up to 2e-3; up to 11 % of preview
  pixels differ by ≥ 1 level, ≤ 0.4 % by ≥ 8. Preview-grade; finals stay `f64`.
- Not done, Tony's call: calling horizon-hugging rays captured earlier than the 300 M age rule (about half the
  remaining steps in the merger band; changes pixels next to the shadows).
