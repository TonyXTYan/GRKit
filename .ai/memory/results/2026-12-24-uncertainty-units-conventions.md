# Uncertainty, units and sign conventions

Date: 24 Dec 2026. Status: built and tested on `claude/units-uncertainty-2026-12-24` (SRKit and GRKit), not merged. Tony asked for it ("shall we support uncertainty propagation? and various units? … and various equation conventions?"); the design choices below are Claude's and await him.

One line: both kits keep computing in their one system, and units, signs and one-sigma spreads are handled where values go in and come out.

- **Where.** `srkit-uncertain` (values with spreads) and `systems.rs` (units) are SRKit's; GRKit adds `measured.rs` and `conventions.rs` in `grkit-metric`. GRKit needs SRKit's branch in its submodule until SRKit has merged it.
- **Representation.** A value carries slopes and curvatures along independent normal sources, so correlations need no bookkeeping, x − x is exactly 0, and the curvature tests the linear approximation.
- **Metric parameters stay `f64`.** Uncertain M, a, Q go through any function by steps of 1σ and 2σ (`through`), not by making every metric generic in its parameters: that would touch each metric and its proofs for no gain in accuracy that a measured σ could show. Coordinates and momenta get exact derivatives, since the code is generic in them already.
- **Kept apart from `Ball`.** A σ is not a bound; no conversion exists.
- **Signs** follow Misner, Thorne and Wheeler's three, with GRKit at (+, +, +).
