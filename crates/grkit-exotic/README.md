# grkit-exotic

What an observer sees looking at a white hole, or from and at a warp bubble. Pictures, their assumptions, how far the engines differ and what they cost: [docs/exotic-views.md](../../docs/exotic-views.md).

The white hole is an exact solution, idealised: no collapse makes one, and what comes out of it is an assumption that each scene names. The bubble's metric is prescribed, and its matter is not known to exist.

| Module | What |
|---|---|
| `hole` | a static eye outside a white hole, charged or not: closed form, fixed steps in lanes, the metric in four dimensions, a 256-bit reference |
| `outburst` | a ball of dust that leaves a white hole and collapses again |
| `bubble` | the passenger's view, and a bubble going by: ray optics in lanes, the metric in four dimensions, a table, a 128-bit reference |
| `voyage` | one trip from rest to rest, seen from the origin, from the destination and from aboard: ray optics, and the time-dependent metric in four dimensions |
| `hit` | what a ray meets, and `compare` |
| `hull` | the shape of that trip's ship, a ball or one with a bow and a stern, and where a straight ray meets it |
| `camera`, `paint` | viewing directions; invented skies, blackbody shift, tone |

Every engine turns a direction into a `Hit { fate, dir, g }`, so they are compared before any colour. The same rays in WGSL: `grkit-render-gpu`, `exotic-gpu`.

```sh
cargo run --release -p grkit-exotic -- hole out.ppm --inside=2 --fov=80
cargo run --release -p grkit-exotic -- outside out.ppm --v=2 --x=-6 --d=4 --fov=110
cargo run --release -p grkit-exotic -- voyage out.ppm --who=destination --t=14 --fov=75
```

Drawing only: nothing here is certified, and nothing decides an arrival.
