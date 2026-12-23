# SIMD and GPU for the Kerr renderer

Date: 18 Dec 2026. Status: settled for SIMD (built, bit-identical, merged); GPU kernel built and measured on a
software adapter only, recommended as a preview path, real-GPU error not measured. Details:
`crates/grkit-render/README.md` ("SIMD", "GPU") and `crates/grkit-render-gpu/README.md`.

- Started on Tony's word (18 Dec 2026, "The same D and GPU", taken as "SIMD and GPU"), with "GPU/SIMD must not
  lose precision silently" and "the f64 CPU renderer stays the oracle" (16 Dec).
- Profile (callgrind, one thread): about 60 % of a Kerr frame is the radial-φ Gauss–Kronrod remainder, about 2 %
  the Jacobi functions, 4 % `pow` in the Carlson stopping rule. The earlier guess that `sn` dominates was wrong.
- SIMD: one GK15 panel per call in 16 plain lanes, each doing the scalar arithmetic in the scalar order; Rust does
  not contract to FMA, so the result is bit-identical by construction. Checked bit for bit on more than 20 000
  rays (`tests/kerr_simd.rs`) and on whole frames (`cmp`), also with `-C target-cpu=native`. Carlson stopping
  constants made constants, checked against `libm::pow` bit for bit. 1.37× on one thread, 1.45× on 4 (cloud Xeon,
  ±3 %).
- Schwarzschild renderers not vectorised: gathers and RK4 table builds, and byte-identity to Node matters more
  (judged from the profile and code, not tried).
- GPU: WGSL `f32` port of the whole Kerr ray (own crate outside the workspace, no CI). On llvmpipe, against the
  `f64` oracle: direct image within 2.5e-5 rad (worst ray), median 2.6e-6; order 2 within 1.2e-3; order ≥ 3 up to
  0.2 rad and in one a = 0.998 ray 1.7 rad; at most 2 rays per megapixel change fate or order; 0.7 % of preview
  pixels differ by ≥ 1 level, ≤ 20 per megapixel by ≥ 8. Inferred, not measured: a real GPU (Metal fast math,
  WGSL `sin`/`cos` only to 2⁻¹¹) does worse; run `kerr-gpu` on the Mac to measure.
- Recommendation: `f32` GPU is fine for previews of the direct and first ring images; ring orders and shadow-edge
  pixels need `f64`. The next large CPU gain would be a closed-form radial φ (Legendre Π of the radial quartic),
  removing the quadrature (inferred, not tried).
