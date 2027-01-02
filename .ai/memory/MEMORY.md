# MEMORY.md

Index of active memory files. One line per file. What was done when, with its pull request, is in [`.ai/sessions/`](../sessions/), one folder for each piece of work.

## How to work

- [Subagent models](feedback_subagent_models.md) — run subagents on Sonnet or Opus to spare the newest model's weekly allowance (Tony, 17 Nov 2026); balance Opus and Sonnet and vary the effort per job (22 Nov).

## In use or built, not settled (`project_*.md`)

- [Known limits](project_known-limits.md) — faults and limits found and not mended (26 Dec 2026, open). Read it before you trust a result at an extreme.
- [Traps](project_traps.md) — what has cost someone time, in the physics, the shaders, the checks and merges (26 Dec 2026). Read it before you change code.
- [Open questions](project_open-questions.md) — what waits for Tony (26 Dec 2026).
- [Certified arrival prototype](project_certified-arrival-prototype.md) — `grkit-arrival`: Schwarzschild light time enclosed in f64 intervals and decided against SRKit's integer ticks (17 Dec 2026, prototype, merged into `claude/dev`); its interval type should give way to `grkit-prec`'s.
- [grkit-metric conventions](project_metric-conventions.md) — geometrised units, (−,+,+,+), generic Metric trait with dual-number derivatives (17 Dec 2026, recommended, awaiting Tony).
- [Uncertainty, units and signs](project_uncertainty-units-conventions.md) — measured holes and points with correlations kept (`grkit-metric` `measured.rs`, on SRKit's `srkit-uncertain`), unit systems in SRKit, MTW's three signs in `conventions.rs`; `f64` bits unchanged (24 Dec 2026, built and merged, design awaiting Tony).
- [Gas round two holes, computed](project_gas-simulation.md) — why it has a space of its own and not the merger lab's, what falls where, and what comes next (2 Jan 2027, first stage built, in review).
- [Two clouds of gas that collide](project_gas-clouds.md) — Newton's gravity from the gas itself, why two rounds of multigrid, what a slider keeps, how the limit of a cloud is known, what comes next (2 Jan 2027, first stage built, in review).

## Results (`results/`)

- [Exact lensing vs the patch](results/2026-12-17-exact-lensing-vs-patch.md) — exact Schwarzschild light built (17 Dec 2026); patch bend within 1% for b > 140m, no photon sphere; matching rule isotropic radius; recommendation on the exact index pending Tony.
- [Demo lens star vs exact GR](results/2026-12-17-demo-lens-star-vs-gr.md) — the first-person demo's lens star measured against exact rays by viewpoint and angle; tables in `docs/demo-lensing/tables.md` (17 Dec 2026, measured).
- [grkit-render](results/2026-12-17-grkit-render.md) — the demo's three lens renderers ported to multithreaded Rust, byte-identical to Node, about 8× faster on 4 cores; closed-form sweep tables with tested bounds (17 Dec 2026, settled).
- [Kerr camera](results/2026-12-17-kerr-render.md) — Kerr per-pixel rays in grkit-render by Mino-time closed forms, any spin and inclination, moving camera, ring-order cap; tested against mpmath, a = 0 Schwarzschild, the Bardeen shadow and grkit-metric; 1024² in 1.2 s on 4 cores (17 Dec 2026, settled).
- [SIMD and GPU for the Kerr renderer](results/2026-12-18-render-simd-gpu.md) — bit-identical batched quadrature, 1.4× (18 Dec 2026, settled); WGSL f32 kernel measured on llvmpipe against the f64 oracle, preview-grade only, real GPU unmeasured.
- [Redshift and brightness](results/2026-12-18-redshift-brightness.md) — per-pixel g for the Kerr camera (static or ZAMO frame, moving camera via SRKit), thin Keplerian disc, Liouville brightness (g⁴, blackbody at gT); tested against the static, flat and a = 0 limits and grkit-metric (18 Dec 2026, settled).
- [Antigravity audit review](results/2026-12-18-antigravity-review.md) — issues #1–#3 (Kerr vortical and axis rays, signed ISCO for a < 0, Schwarzschild shadow inside the photon sphere) fixed and merged, plus a Jacobi `sn cn dn` NaN fix (18 Dec 2026, settled).
- [Method interface](results/2026-12-21-method-interface.md) — `grkit-methods`: every method tagged exact / approximate / data with a tested domain; Born, SR patch, thin-lens ring measured against exact; superposed Kerr–Schild binary with residual ∝ M/d (21 Dec 2026, accepted, built).
- [SXS import](results/2026-12-21-sxs-import.md) — the first data method: SXS:BBH:0180 and 0305 from Zenodo (CC-BY), remnants within published fits, ringdown within 7e-4 of the Kerr QNM, kick and energy consistent (21 Dec 2026, built).
- [QNM solver and PN inspiral](results/2026-12-21-qnm-pn.md) — Kerr QNMs by Leaver's method, equal to the `qnm` package to 1e-11 (5e-9 at a = 0.99); TaylorT4 3.5PN within 0.03 rad of SXS:BBH:0180 to Mω₂₂ = 0.12, driving the binary metric (21 Dec 2026, built).
- [Merger demo](results/2026-12-21-merger-demo.md) — SXS:BBH:0305 rendered with every regime labelled (approximate PN superposition, approximate merger band, exact Kerr remnant, SXS strain as data) on the Pages site (21 Dec 2026, built).
- [Merger render speed-up](results/2026-12-21-merger-speed.md) — `Jet4` one-pass metric derivatives, spline lookup, per-pixel threads: about 4× faster, bit-identical to the reference on whole frames; WGSL f32 merger kernel measured on llvmpipe, preview-grade (21 Dec 2026, built).
- [Real-time merger flight](results/2026-12-21-merger-realtime.md) — one sky map per event for the normal observer, so turning and boosts are exact and free; maps within 8e-5 rad (median) of the `f64` reference on a software GPU, speed on a real GPU unmeasured (21 Dec 2026, built, merged into `claude/dev`).
- [Wide types in grkit-metric](results/2026-12-23-wide-metric.md) — metric, connection, curvature and geodesic equations on certified balls and big floats at 128 to 1024 bits, `f64` bits unchanged; stepped geodesics uncertified by type (23 Dec 2026, built, merged into `claude/dev`).
- [Numerical picks](results/2026-12-23-numerical-picks.md) — which method for which job is in `bench/numerics/PICKS.md`; this keeps what the comparison taught (23 Dec 2026, settled).
- [Proofs and second routes](results/2026-12-23-proofs-and-second-routes.md) — Lean, SymPy, and Wolfram as an option only (23 Dec 2026, settled).
- [Exotic, and labelled so](results/2026-12-25-exotic-labelled.md) — how white holes, throats and warp bubbles are labelled, and what their pictures assume (25 Dec 2026, settled).
- [Labs](results/2026-12-26-labs.md) — how the live labs are put together, how the page is published, and what nobody has tried (26 Dec 2026, settled).
- [History rewritten without the videos](results/2026-12-26-history-without-videos.md) — commit ids from 18 December on changed; never merge or push from a clone made before 26 December.
- [The merger lab](results/2026-12-26-merger-lab.md) — IMRPhenomD for the whole (2, ±2) signal, two Kerr–Schild terms that become one for the picture, light by coordinate time without time derivatives; compared with LALSimulation and thirteen SXS runs (26 Dec 2026, built, merged into `claude/dev`).
- [The merger lab, live](results/2026-12-26-merger-live.md) — the same rays by WebGPU with a net of rays and a cubic between them, an eye that goes anywhere, holes that change while they fall, the limits in the picture (26 Dec 2026, built, merged into `claude/dev`).
- [The wave lab](results/2026-12-26-wave-lab.md) — `grkit-waves`: free masses, LIGO, Virgo, KAGRA, LISA and their noise, a drawn hypothetical source, where a wave came from; the lab "message" and a film of GW170814 (26 Dec 2026, built, in review).
- [The stellar collision lab](results/2026-12-31-stellar-lab.md) — moved here from its own repository: a page of its own, Newtonian gas beside a remnant and a merger, its runs on `assets-only` (31 Dec 2026, built, in review). Its older decisions: [the gas and its playback](results/2026-12-21-stellar-sph-and-replay.md), [the merger page](results/2026-12-22-stellar-merger-page.md).
- [Gas round the labs' holes](results/2027-01-02-gas-in-the-labs.md) — off until asked for, thin or thick: a disc in the lens lab, and a disc round each hole and a ring round both in the merger lab: what is computed, what is only drawn, and the errors against the closed form for Kerr discs (2 Jan 2027, built, in review).
