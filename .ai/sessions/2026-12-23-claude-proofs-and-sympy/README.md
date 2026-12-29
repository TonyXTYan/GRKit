# Lean and SymPy as second routes

23 December 2026. The SymPy checks came with [pull request 4](https://github.com/TonyXTYan/GRKit/pull/4); the proofs moved into `lean/` with [6](https://github.com/TonyXTYan/GRKit/pull/6).

- `oracle/cas/` derives the formulas again and compares the compiled code. It found the missing self-spin flux, mended in c263c62.
- **Pull request 6:** `isco_kerr` ignored the sign of the spin, and captured legs of `sweep_between` lost their digits when they were short in 1/r. The bridge had not drawn such inputs before. On the old code it now reports 184 differences, on the new none.
- **Left:** short legs in `time_between` and in `grkit-match`. The rules are in [proofs and second routes](../../memory/results/2026-12-23-proofs-and-second-routes.md).
