# 17 Dec 2026: exact lensing in GRKit, against the patch

Branch `claude/lensing-2026-12-17` off `claude/dev` (c0c4ad0).

## Done
- Workspace (toolchain pinned like SRKit's, srkit excluded from the workspace, srkit-gr/srkit-core as dev-deps through the submodule).
- `grkit-num`, `grkit-schwarzschild`, `grkit-match`; 21 tests; 40-digit mpmath oracle (`oracle/`); comparison example and plot (`docs/lensing-vs-patch/`).
- CI: one job, claude/** pushes and PRs only, cancel-in-progress.

## Numerical notes
- Deflection for b ≥ 20m uses the integral with π removed; 2φ(∞) − π loses b/(4m) ULP.
- Radii within 8 ULP below the periapsis snap to it (grazing rays computed from a radius).
- Near b_c the image's swept angle is conditioned like b/(b − b_c); tests allow for it.
- Shapiro at fixed endpoints: exact − chord formula = Teyssandier & Le Poncin-Lafitte second order; checked to rounding for the Sun; diverges in powers of 4mR/b_s² beyond ~0.2.

## Open (Tony's to decide)
- Whether the demo moves to the exact isotropic index (would make its light general relativity, to be labelled so).
- Kerr next (Carlson reduction, Gralla & Lupsasca 2020); the index trick does not extend to spin.
- PLAN.md (claude/plan-2026-12-15) and the audit branch are still unmerged; this branch does not touch them.
