# Wider proofs, and `claude/dev` into `main`

26 December 2026. Pull requests [13](https://github.com/TonyXTYan/GRKit/pull/13), [14](https://github.com/TonyXTYan/GRKit/pull/14) (SRKit's pin) and [15](https://github.com/TonyXTYan/GRKit/pull/15), to `main`.

- **Proofs** for the Kruskal chart, radial fall with charge, throats, warp bubbles, DOP853 and the sign conventions. Without the two newest crates 259 of 310 functions are covered (84%). [`lean/README.md`](../../../lean/README.md) has the live count.
- **No fault turned up,** in 75,550 numbers of the bridge.
- **Found in review:** `Conventions.lean` was not imported in the root module, so nothing had checked it.
- **The new SRKit pin** moves no number: tests, oracle, bridge and test renders are the same to the last bit.
