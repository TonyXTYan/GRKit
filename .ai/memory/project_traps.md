# Traps for whoever changes GRKit

Date: 26 Dec 2026. Status: kept up to date as traps are found or removed. Each cost someone time.

**Physics**

- **Boost by local speed, not coordinate speed.** An observer who moves at coordinate speed v in isotropic coordinates has local speed n v, n being the isotropic index. The wrong one puts aberration out by degrees near a heavy star.
- **Rays traced back in time hug a horizon** in ingoing Kerr–Schild coordinates and never get inside. A tracer needs its own rule for calling them captured.
- **The radius in a spinning hole's formulas is Boyer–Lindquist's.** A circle at r is a little longer than 2πr.
- **A cut-off is not an escape.** Decide by the energy whether a body is bound. The orbits lab once called a bound ship free because it had left the picture.
- **A clock's rate is not the shift of its light.** Say which one a colour shows.

**Numbers**

- `f64::min` and `f64::max` swallow a NaN. Test for it first.
- `tests/f64_bits.rs` pins results. Before you retake a hash, put the old code back and see the old hash return.
- `-C target-cpu=native` made the merger renderer 2.2 times slower on the cloud machine.

**Shaders**

- naga accepts a constant expression that is NaN; Chrome and Safari refuse the whole shader (5af7e5b). A pass on wgpu does not mean that a browser takes it.
- When a page looks coarse, find out whether the browser has no WebGL or a slow card before you mend it. One fix went to the wrong case.

**Checks**

- `crates/grkit-render-gpu` and `bench/numerics` are outside the workspace and CI. Both broke unseen when `Real` gained items. Build them by hand after a change to a trait.
- A new Lean file must be imported in `GRKitChecks.lean`, or neither the build nor the axiom check sees it.
- The submodule `srkit/` and the SRKit pin in `lean/` move together.

**Branches that meet**

- `lean/README.md`, `lean/coverage.tsv` and `oracle/cas/README.md` hold counts. The second branch to merge counts again.
- Review findings come as review threads and also as plain comments. Read both just before a merge.
- Never push or merge from a clone made before 26 December ([why](results/2026-12-26-history-without-videos.md)).
