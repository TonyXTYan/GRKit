# MEMORY.md

Index of active memory files. One line per file.

- [Subagent models](feedback_subagent_models.md) — run subagents on Sonnet or Opus to spare the newest model's weekly allowance (Tony, 17 Nov 2026); balance Opus and Sonnet and vary the effort per job (22 Nov). Copied from The-Special-Relativity-Game.
- [Exact lensing vs the patch](results/2026-12-17-exact-lensing-vs-patch.md) — exact Schwarzschild light built (17 Dec 2026); patch bend within 1% for b > 140m, no photon sphere; matching rule isotropic radius; recommendation on the exact index pending Tony.
- [Certified arrival prototype](results/2026-12-17-certified-arrival-prototype.md) — `grkit-arrival`: Schwarzschild light time enclosed in f64 intervals and decided against SRKit's integer ticks (17 Dec 2026, prototype, merged into `claude/dev`); its interval type should give way to `grkit-prec`'s.
- [Demo lens star vs exact GR](results/2026-12-17-demo-lens-star-vs-gr.md) — the first-person demo's lens star measured against exact rays by viewpoint and angle; tables in `docs/demo-lensing/tables.md` (17 Dec 2026, measured).
- [grkit-metric conventions](results/2026-12-17-grkit-metric-conventions.md) — geometrised units, (−,+,+,+), generic Metric trait with dual-number derivatives (17 Dec 2026, recommended, awaiting Tony).
- [grkit-render](results/2026-12-17-grkit-render.md) — the demo's three lens renderers ported to multithreaded Rust, byte-identical to Node, about 8× faster on 4 cores; closed-form sweep tables with tested bounds (17 Dec 2026, settled).
- [Kerr camera](results/2026-12-17-kerr-render.md) — Kerr per-pixel rays in grkit-render by Mino-time closed forms, any spin and inclination, moving camera, ring-order cap; tested against mpmath, a = 0 Schwarzschild, the Bardeen shadow and grkit-metric; 1024² in 1.2 s on 4 cores (17 Dec 2026, settled).
- [SIMD and GPU for the Kerr renderer](results/2026-12-18-render-simd-gpu.md) — bit-identical batched quadrature, 1.4× (18 Dec 2026, settled); WGSL f32 kernel measured on llvmpipe against the f64 oracle, preview-grade only, real GPU unmeasured.
- [Redshift and brightness](results/2026-12-18-redshift-brightness.md) — per-pixel g for the Kerr camera (static or ZAMO frame, moving camera via SRKit), thin Keplerian disc, Liouville brightness (g⁴, blackbody at gT); tested against the static, flat and a = 0 limits and grkit-metric (18 Dec 2026, settled).
- [Antigravity audit review](results/2026-12-18-antigravity-review.md) — issues #1–#3 (Kerr vortical and axis rays, signed ISCO for a < 0, Schwarzschild shadow inside the photon sphere) fixed and merged, plus a Jacobi `sn cn dn` NaN fix (18 Dec 2026, settled).
- [Method interface](results/2026-12-21-method-interface.md) — `grkit-methods`: every method tagged exact / approximate / data with a tested domain; Born, SR patch, thin-lens ring measured against exact; superposed Kerr–Schild binary with residual ∝ M/d (21 Dec 2026, accepted, built).
- [SXS import](results/2026-12-21-sxs-import.md) — the first data method: SXS:BBH:0180 and 0305 from Zenodo (CC-BY), remnants within published fits, ringdown within 7e-4 of the Kerr QNM, kick and energy consistent (21 Dec 2026, built).
