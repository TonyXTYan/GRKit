# grkit-waves

Weak gravitational waves on their way past the Earth: what they do to it, what detectors read, and how several of them together tell where a wave came from. Method, checks and limits: [docs/labs.md](../../docs/labs.md#draw-a-gravitational-wave).

| Module | What |
|---|---|
| `wave` | a plane wave with both polarisations at any place and time, how distances between free masses change, and the long-wave limit |
| `earth` | places on the ellipsoid, directions, sidereal time, and how far rock lags behind free masses |
| `detector` | LIGO's two, Virgo and KAGRA by their surveys, LISA on its orbit; antenna patterns, and readings with arms of any length |
| `noise` | published noise curves, signal-to-noise ratio, timing accuracy, recordings with random noise in them |
| `drawn` | a hypothetical source: two equal masses, mirror images of each other, on any drawn path; quadrupole formula |
| `locate` | the circle that two detectors leave, the two directions that three leave, and a search over the whole sky |

```rust
use grkit_waves::detector::{delay, SITES};
use grkit_waves::earth::direction;

let [hanford, livingston, ..] = SITES.map(|s| s.detector());
// GW170814 stood over 73.0° W, 45.0° S when it came by
let n = direction((-72.97f64).to_radians(), (-44.95f64).to_radians());
assert!((1e3 * delay(&n, &livingston, &hanford) - 8.4).abs() < 0.1);
```

Metres and seconds, and first order in `h`. The waveform of a merger is not here but in `grkit-methods` (`phenom_d`); `grkit-web` puts the two together.

Tests: `cargo test --release -p grkit-waves`, half a minute on four cores, most of it for 400 made-up sources whose place is looked for in noise. References from LALSuite: `oracle/waves_reference.py`. Derivations: `python3 oracle/cas/run.py WAV`.
