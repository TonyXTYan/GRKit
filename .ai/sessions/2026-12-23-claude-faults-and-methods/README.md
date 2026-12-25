# Faults mended, methods compared, wide types, and the first merge to `main`

23 December 2026. [Pull request 4](https://github.com/TonyXTYan/GRKit/pull/4), to `main`, whose text lists each branch.

- **Mended:** launches from inside the photon sphere, the enclosure of 3m, the search that could bounce, the flux that each spin radiates by itself, `Fixed`'s range, and rounding below 2^−1022. Each has a test that fails on the old code.
- **Methods:** compared first in `bench/numerics`, then built. See [the picks](../../memory/results/2026-12-23-numerical-picks.md).
- **Only the merge showed:** one pinned hash moved, by at most 2e-14, because of the new search; `bench/numerics` did not compile; and the merger film had to be rendered again, because the holes move by about 0.001 M.
- **Found in review and mended:** `sweep_between` lost short legs far from the hole; `integrate` stopped refining when its bounds were reversed.
