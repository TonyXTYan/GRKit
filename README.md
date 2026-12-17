# GRKit

The general-relativity sibling of [SRKit](https://github.com/TonyXTYan/SRKit): curved spacetime, for black holes, horizons, photon spheres, geodesics and what an observer near a hole sees. SRKit stays flat; its gravity is a patch on special relativity, not general relativity.

Status: planning, with a first piece built: exact light rays round a Schwarzschild mass (deflection, capture, travel time, images) and a comparison with SRKit's gravity patch, in [docs/lensing-vs-patch.md](docs/lensing-vs-patch.md); a multithreaded, byte-faithful port of the first-person demo's lens renderers in [crates/grkit-render](crates/grkit-render/README.md); and exact metrics and geodesics for Kerr, Kerr–Newman, Reissner–Nordström, Kottler and the Ellis wormhole in [crates/grkit-metric](crates/grkit-metric/README.md).

```
git clone --recurse-submodules https://github.com/TonyXTYan/GRKit
```

Notes for agents: [AGENTS.md](AGENTS.md).
