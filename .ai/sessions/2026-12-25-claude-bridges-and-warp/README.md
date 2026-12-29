# White holes, throats and warp bubbles as metrics

25 December 2026. Pull requests [9](https://github.com/TonyXTYan/GRKit/pull/9) and [10](https://github.com/TonyXTYan/GRKit/pull/10).

- **Built:** `grkit-bridges` (seven models) and `grkit-warp` (two flows, two walls), with the light, the bodies and the matter in each.
- **Checked:** Rust tests, SymPy BRI-1 to BRI-5 and WRP-1 to WRP-4. The Lean proofs followed in [pull request 13](https://github.com/TonyXTYan/GRKit/pull/13).
- **Found in review and mended:** `Kruskal` gave a certified ball with no bound behind it, and now gives NaN; a residual lost its digits near the singularity; times along the axis were wrong for a bubble that flies towards −x; and 1 − f was formed by subtraction.
- **Labels** for all of this: [results](../../memory/results/2026-12-25-exotic-labelled.md).
