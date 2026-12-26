# Measured holes, and other texts' signs; pins

24 December 2026. Pull requests [7](https://github.com/TonyXTYan/GRKit/pull/7) (pins) and [8](https://github.com/TonyXTYan/GRKit/pull/8).

- **Built:** `measured.rs` and `conventions.rs` in `grkit-metric`. The design is in the [project note](../../memory/project_uncertainty-units-conventions.md), the derivation in [`docs/measured.md`](../../../docs/measured.md).
- **Checked:** slopes by hand, in SymPy and against displaced runs; spreads against sampling; the curvature code run on −g for four metrics.
- **Left:** no Lean proof of the sign table at the time (it came with pull request 13); which author uses which signs is from the literature and was not checked against the books.
- **Order.** SRKit's part had to merge first, because the submodule pointed at its branch.
