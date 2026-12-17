# Exact Schwarzschild light, and where SRKit's gravity patch holds

Date: 17 Dec 2026. Status: settled (built and tested on `claude/lensing-2026-12-17`). Write-up:
`docs/lensing-vs-patch.md`.

- Tony asked (17 Dec 2026): "build this gravitational lensing effects in GR kit exactly? then test it against the SRKit mod?" Taken as the go-ahead to start code for this piece, although the plan (PLAN.md) is not yet approved.
- Crates: `grkit-num` (Carlson R_F, Legendre K/F, GK15, bisection), `grkit-schwarzschild` (exact null geodesics), `grkit-match` (the patch's rays in closed form, comparisons).
- Matching rule: the patch's radius is the isotropic radius; its time is Schwarzschild t; b is the same invariant; a static observer's angles are isotropic coordinate angles (conformal flatness).
- Result: patch bend within 1% for b > 140m (Born 4m/b: b > 295m), within 10% for b > 16.6m; no photon sphere; capture edge 26–52% small for R ≤ 3m; Einstein ring from an observer within 1% for ρ_o > 1200m.
- The chord Shapiro formula (SRKit `shapiro_delay_between`, demo `shapiroLen`) fails on long grazing paths through the enhanced term −2m²R/b_s²; tracing the ray fixes it.
- Recommendation (Tony to decide): the exact isotropic index (1 + h)³/(1 − h), h = m/2ρ, in the demo's Fermat tracer is exact GR for static observers (tested on the integrals, not in JS).
- Weak-field series A6 coefficient is 255255π/256 (not /1024), checked to 50 digits.
