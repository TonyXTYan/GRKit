# The first-person demo's lens star against exact GR, by viewpoint and angle

Date: 17 Dec 2026. Status: measured (branch `claude/demo-lensing-2026-12-17`). Tables: `docs/demo-lensing/tables.md`.

- Tony asked (17 Dec 2026): "test light bending from various angles vs various view point?" for the heavy object in the first-person demo.
- Method: the demo's own `src/lens.js` (Born default, 32/256-step march, RK4 `trace`, `nearPoint`) run in Node by `tools/demo_lens/demo_views.mjs`; exact rays from `grkit-match` (`examples/demo_views.rs`); compared by `tools/demo_lens/compare.py`. Demo distances read as isotropic radii.
- Check on the mapping: the demo's RK4 `trace` equals the patch index solved exactly to 2.5e-7° on every ray.
- Scene star (B: r_g 1 m, R 10 m) seen from 40 m: dark disc 1.5% small, Einstein ring 9.5% small (18.04° v 19.93°), sky off by more than 1° out to 33° from the star. Star C (r_g 3 m) is off nearly everywhere close in; its disc is 15% small at every distance. From 10 km all three are within 0.1° (C within 1°).
- The stepped march is barely better than Born: the error is the patch's index 1 + 2m/ρ, not the Born step. The exact isotropic index (1+h)³/(1−h) would remove it (recommendation, Tony to decide).
- Bug, not fixed: `lensMarch` with `lensSteps > 0` steps backwards (u0 > 1.5) within about 4.1° of straight away from the star and reports a hit there. Found in the JS; the shader shares the code path (inferred).
