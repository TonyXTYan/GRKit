# grkit-bridges

White-hole outflow, and passage between regions, only in spacetimes that have them. `no_std`, `libm` only. The derivations, numbers and limits are in [`docs/bridges.md`](../../docs/bridges.md).

An astrophysical black hole is not a way to anywhere: collapse makes neither the white hole nor the second exterior. Each model carries a label (`MODELS`): *exact solution, idealised extension*, or *speculative*.

| Item | Where |
|---|---|
| Maximal Schwarzschild in null Kruskal–Szekeres coordinates: regions, bridge radius, a body thrown out of the white hole in closed form (`Cycloid`) | `kruskal` |
| Chart maps for Penrose and Kruskal diagrams: compactification, tortoise coordinates, inverses in every region, collapse ([docs/diagrams.md](../../docs/diagrams.md)) | `diagrams` |
| `Eddington<S>`: ingoing coordinates through every horizon, for Reissner–Nordström, Kottler and the black bounce. `TimeReversed<M>`: a white hole from any black hole's chart | `charts` |
| Radial fall in closed form for any energy, the turn inside r₋, surface gravity, the shift of light met on the way | `radial` |
| `CompactThroat` (matter for \|l\| < a, flat outside) and `BlackBounce` (Simpson–Visser). For any static spherical metric: matter, tides, null-energy integral, crossing times, angle swept by light. The Ellis metric is `grkit-metric`'s | `wormhole` |

```sh
cargo run --release -p grkit-bridges --example passages    # the reference tables
cargo test --release -p grkit-bridges
python3 oracle/cas/run.py BRI                              # SymPy and mpmath
```

`CompactThroat` and `BlackBounce` keep `grkit-metric`'s rules and give enclosures in balls. `Kruskal` returns NaN there: its radius is the root of an equation, found in `f64` with no error bound.
Its derivatives are exact to third order, which is what curvature needs. The integrals of `wormhole` take a path of points: put one at every edge of the matter.
