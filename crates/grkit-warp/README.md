# grkit-warp

Toy warp bubbles: a flat bubble carried at a chosen coordinate speed `v` through flat space. `no_std`, `libm` only, deterministic.

**The metric is prescribed and the matter solved for.** That matter has negative energy density and is not known to exist, and nothing here says that a bubble can be made, steered or stopped. This is geometry to compute with, not a propulsion proposal. Derivations, reference numbers, checks and caveats: [docs/warp.md](../../docs/warp.md).

Units G = c = 1 with one length unit, signature (−, +, +, +), as in [`grkit-metric`](../grkit-metric/README.md), whose curvature and geodesic code it uses.

| Item | Where |
|---|---|
| Profiles: Alcubierre's `tanh`, and a C³ wall of finite thickness with exactly flat space on both sides | `shape` |
| `ds² = −dt² + \|dx − β dt\|²` for Alcubierre's flow and for Natário's without expansion, in the lab chart and the co-moving one | `bubble` |
| Einstein tensor, energy density, expansion, null energy, total negative energy | `matter` |
| Rays to and from the centre, frequency shift `1 − v n_x`, times along the axis, horizon and its rate, Mach cone, dust drag | `light` |

```rust
use grkit_warp::{light, Bubble, Wall};
let ship = Bubble::alcubierre(2.0, Wall::new(1.0, 1.5));
let r = light::horizon_radius(&ship);                     // 1.25: forward signals from the centre stop here
let cone = light::mach_cone(&ship);                       // and stay behind a cone of half-angle 30°
let s = light::sight(&ship, &[-0.5, 0.8660254, 0.0], 50.0);
println!("{:?} {}", s.from, s.shift);                     // looking 120° off: light from 113.0°, at 0.218 of its frequency
```

`cargo run --release -p grkit-warp --example warp` prints the tables of docs/warp.md. Tests: `cargo test -p grkit-warp --release`; SymPy and mpmath: `python3 oracle/cas/run.py WRP`.

Limits: constant `v`, no back-reaction, rays integrated and not certified, `Tanh` not certified in balls (`Wall` is).
