# Review of Antigravity's GRKit audit fixes (issues #1–#3)

Date: 18 Dec 2026. Status: settled (merged into `claude/dev` at 70f3fd1, CI green). Branch reviewed:
`antigravity/audit-fixes-2026-12-18` (3ab5875); merged with one extra fix via `claude/antigravity-review-2026-12-18`.

- Asked by Tony (18 Dec 2026, through the coordinator): check Antigravity's issues and fixes, merge what works.
- #1 Kerr vortical polar motion (`kerr/ray.rs`, `kerr.wgsl`): the ψ₀ start lost precision (cancellation) and gave NaN
  on λ = 0 axis crossings. Fix: split at the mid-point of (x₋, x₊) and use the better-conditioned sn²/cn² on each
  half; λ = 0 rays add π per axis crossing. Tested: 201 escaping vortical rays (a = ±0.5, ±0.9, ±0.998;
  r_o = 4, 12, 50; q_θ = 0 and λ = 0 included) against `grkit-metric` `integrate_mino`: before, NaNs and errors up to
  1.3 rad; after, 0 NaN, worst 4.6e-12 rad. GPU (llvmpipe, outward frames): 99.9th percentile 0.43 → 1e-4 rad.
- Found on the way, not in the issues: `Jac::new` (Landen descent) stalls for some m (8 of 2000 near 0.94, e.g.
  0.9435) one ulp above its stop, leaving `land[31]` at zero and NaN `sn cn dn` for every u at that m; 3–35 NaN rays
  per 257² outward Kerr frame, mostly non-vortical. Fixed by stopping on the last slot (CPU and WGSL). Converging m
  bit-for-bit unchanged; mpmath agreement 4e-15 incl. the stalled m (`tests/kerr_ell.rs`).
- #2 retrograde ISCO (`shift.rs`): sign of the root flips with a, matching the signed-a (BPT) convention already
  used by `keplerian`/`page_thorne`; a = −0.9 gives 8.717352. Inferred: a disc always prograde to the hole (|a|) would
  be another convention; the signed one is kept.
- #3 Schwarzschild shadow inside the photon sphere (`grkit-match` `dark_disc`, `exact.rs` `Exact::edge`): for
  2m < r < 3m the edge is π − asin(b_c √(1−2m/r)/r). Tested by own RK rays at r = 2.5m: edge 111.64° (old 68.36°).
- Checks run: fmt, clippy -D warnings, `cargo test --workspace --release` (122 passed), wasm32 build, oracle_check.
