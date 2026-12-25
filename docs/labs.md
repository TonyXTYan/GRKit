# The labs on the site

[tonyxtyan.github.io/GRKit](https://tonyxtyan.github.io/GRKit/#labs) has three labs that run in the reader's own browser. This page says what each computes, how that was
checked, and how to put one in a page of your own or write another.

The physics is this library's. `crates/grkit-web` compiles the crates below to WebAssembly (232 KB, 91 KB as it travels), and `labs/kit/gr.js` calls it. No formula of general
relativity stands in a lab's own file. The layout, the player, the panels and the saving of films are [QMKit](https://github.com/TonyXTYan/QMKit)'s, copied from one commit
that `labs/qmkit.json` names, with a checksum for each file and the few changes written out in `labs/tools/from_qmkit.mjs`.

Units: G = c = 1, and lengths and times in units of the hole's mass M, as GM/c² and GM/c³.

## Black hole orbits

Throw a ship round a hole and see where it goes. `crates/grkit-web/src/orbits.rs`.

**Why orbits stop.** Without spin the ship obeys

    (dr/dτ)² = E² − V(r),   V = (1 − 2/r)(1 + L²/r²).

The part −2L²/r³ is what Newton does not have. It is attraction that grows with the sideways motion, so for r small enough more speed no longer holds the ship up. The two flat
places of V merge at L² = 12, r = 6: the innermost stable orbit. There the least tap inwards is enough. In the lab a throw at 0.5 c from r = 6 goes round for ever. The same throw 1% slower
ends inside. The chart under the picture is √V with the ship's E across it.

**Why they do not close.** With u = 1/r the turn from one closest point to the next is

    Δφ = 2 ∫ du / √(2(u − u₁)(u₂ − u)(u₃ − u)),   u₁ + u₂ + u₃ = 1/2,

and it is 2π only for u₃ → ∞. For wide orbits the excess tends to Einstein's 6π/p. The lab gives both, so the reader sees how far the first term falls short: 86.6° against the
whole 141.1° for the rosette that it opens with. As u₂ → u₃ the turn grows without bound, which is the preset "Zoom and whirl".

**Method.** The path is a geodesic of Kerr's metric in Kerr–Schild coordinates, which are regular at the horizon, by `grkit-metric`'s integrator of order 8. The closest and farthest
points, the turn and the period come from the closed form in `grkit-prec`, which shares only the constants of motion with it. The speed and direction of the throw are those that an
observer hovering there measures, dragged round with the hole where it spins. The faraway time and angle are t = t_K − ∫(2r/Δ)dr and φ = φ_K − ∫(a/Δ)dr.

| Claim | Check |
|---|---|
| turn, period, ends of a bound orbit | path against the closed form, turn 2e-4 and period 1e-4 relative, several spins (`tests/orbits.rs`); closed form against quadratures written apart, turn 1e-7 (`labs/tests/numbers.test.mjs`) |
| innermost stable orbit, both ways round | SRKit's closed form, 1e-12; Bardeen, Press and Teukolsky's formula |
| a fall from rest | the cycloid's time to the horizon; the clock's rate (1 − 2/r)/E |
| a body near a spinning hole ends up going round with it | its rate of turning against the horizon's a/2r₊, 1e-3 |
| the dotted orbit of Newton's gravity, straight throws included | the cone's own equation; Newton's law in small steps, 0.01 GM/c² |

**Limits.** The ship is a test body: it does not move the hole and radiates nothing. With spin the orbit is in the hole's equator. With spin the fall is followed to the inner horizon and
no further, because no real hole is expected to look like the formulas there. A ship of energy below 1 is kept, and is followed out to r = 1000. One that turns back only beyond that is said to be kept, but its turn is not drawn. The radius is Boyer and Lindquist's r: with spin a circle at r is a little longer than 2πr. The colour is dτ/dt, not the shift of the ship's light, which depends on its motion and the way to the eye. A path is drawn for 24 rounds.

## A black hole lens

Drag a hole over an invented sky. `crates/grkit-web/src/lens.rs`, and `labs/parts/lens-view.js` for the pixels.

**One function is enough.** The hole does not spin and the eye hovers at rest at r, so a ray stays in the plane of the eye, the hole and the way it looks. Seen at the angle θ from the middle
of the hole, it left the sky at the angle

    β(θ) = π − sweep(θ),   (du/dφ)² = 1/b² − u² + 2u³,   b = r sin θ / √(1 − 2/r),

from the hole's direction. `sweep` is the angle that it turns through round the hole, an elliptic integral in closed form (`grkit-schwarzschild`). β < 0 is the other side of the hole, and β < −π has
been all the way round.

- **The black disc** ends where b = √27, at sin θ = √27 √(1 − 2/r)/r. It is not the horizon. Seen from far away it is 2.6 times as wide as the horizon would be if light went straight.
- **A galaxy behind the hole does not vanish.** β = 0 has a solution with θ > 0, and by symmetry it holds all round the hole: Einstein's ring.
- **Off the line there are two images**, one outside the ring on the galaxy's own side and one inside it on the other side. The rest are packed against the disc's edge, each pair about e^(2π) = 535 times closer to it than
  the pair before.
- **Brightness.** A surface keeps its brightness, so an image is as much brighter in all as it is larger: Σ |sin θ dθ| / |sin β dβ|. Stars are points here, and the lab draws each at its first two images with
  that brightness.

**Method.** The picture reads β from a table of 1,024 values, spaced evenly in ln(θ − θ_edge) because β runs away as a logarithm there. WebGL 2 does it for each pixel in single precision. Where a browser has no WebGL 2 the
processor draws the same picture in double precision, coarser.

| Claim | Check |
|---|---|
| β | `grkit-schwarzschild`'s own `image`, 1e-7; a quadrature written apart, 1e-5 (`labs/tests/numbers.test.mjs`) |
| the table | against the closed form between its rows: 1.3e-4 rad or better (`tests/lens.rs`) |
| places and brightness of the images | the same quadrature: 1e-6 rad, and 2 parts in 10,000 |
| far away it is the thin lens | θ_ring → √(4M/D) and its next order |
| the shader | below |

**The shader's error.** `labs/tools/check_shader.mjs` runs the very shader of the lab, told to give out β instead of a colour, and compares each of 1200 × 750 pixels with the closed form in double. The hole is once in the middle and once to the side. The worse of the two:

| eye at | 99.9% of pixels: β within | worst pixel: β within | as a shift in the picture | pixels on the wrong side of the disc's edge |
|---|---|---|---|---|
| 8 GM/c² | 4.6e-3 rad | 1.0 rad | 0.005 pixels | 1 of 900,000 |
| 40 GM/c² | 5.2e-4 rad | 0.35 rad | 0.021 pixels | 0 |
| 120 GM/c² | 1.1e-4 rad | 0.34 rad | 0.025 pixels | 1 of 900,000 |

The worst pixels touch the edge of the disc, less than 0.0001 rad from it, where the whole sky is squeezed into a thousandth of a pixel. No picture is right there at any precision, because one pixel holds many skies. Measured on Mesa's software
renderer. That a graphics card does as well is inferred, not tested: WebGL lets its logarithm be a little less exact.

**Limits.** No spin, and an eye at rest. The sky and its colours are invented, and are drawn as without the hole: at rest at r everything would be raised in frequency by 1/√(1 − 2/r), 2.6% at 40 GM/c². Images beyond the second
are in the picture of the galaxies and clouds, but not among the stars.

## A warp trip

One trip by warp bubble from rest to rest, in four windows: from the origin, from the destination, and ahead and astern from the ship. `crates/grkit-web/src/trip.rs`. The scene, the metric and the derivations are those of
[exotic-views.md](exotic-views.md) §4. The metric is prescribed and the matter solved for ([warp.md](warp.md)): a toy, and no plan for a ship.

**Three facts that the windows show**, all from light going at 1 outside the bubble:

- **From the origin** a ship that leaves at v is seen slowed by 1/(1 + v), whatever v is. It seems to go at v/(1 + v), always less than light.
- **From the destination**, for v > 1, nothing is seen of the trip while it lasts. Light sent ahead on the way cannot leave through the front wall until the bubble slows down. So the ship is there while light from before the start is still coming in, and is
  seen twice: here, and waiting at the origin. The ship is never seen to leave. The old image ends when the light arrives that the bubble had run over.
- **From aboard**, ahead, the destination's clock runs at up to 1 + v. Astern, for v > 1, light from behind does not catch up, and the last of it fades to nothing.

**Method.** Each pixel is a ray followed back through the bubble's wall, by the steps of `grkit-exotic`'s `voyage`. The graphics card does that for every pixel of the screen (`labs/parts/trip-view.js`), in single precision, with GRKit's sky, stars and colours in its textures. Where a card is slow it draws fewer pixels while the trip plays or is dragged, down to a sixteenth, and the clock is never slowed down for them. Once nothing has moved for 0.15 s it works out every pixel of the screen, strip by strip. GRKit
follows the same rays in double precision in a worker, for a small picture of each window: the clocks in the captions and in the panel come from that one. Without WebGL 2, or when the reader asks for it under Advanced, the lab shows GRKit's own pixels. Without WebGL 2 these too are as many as the device manages while the trip plays, and get finer by steps once it stands still, as long as a step takes less than about 1.5 s. There the views from aboard use a table of 721 crossings of the wall instead of one for each pixel (`Voyage::aboard`), and go back to a
real crossing where two rows of the table differ too much.

**The shader's error.** `labs/tools/check_trip_shader.mjs` runs the lab's shader without a browser and compares 48 windows (four trips, one with Natário's bubble, four views, three times) of 240 × 135 pixels with GRKit's rays in double precision and steps four times finer. In the worst window:

| | Alcubierre's bubble | Natário's |
|---|---|---|
| pixels that end on another body | none | 0.02% |
| direction, for 99% of pixels | 6.4e-5 rad | 7.1e-4 rad |
| time at which the light left | 1.6e-4 s | 4.8e-3 s |
| frequency | 1.1e-4 | 6.9e-4 |
| colour | 2.1 of 255 | 3.8 of 255 |

As with the lens this is Mesa's software renderer, and that a real card does as well is inferred.

| Claim | Check |
|---|---|
| clocks and frequencies in the four windows | a second engine that knows only the metric and Hamilton's equations: 0.02 s and 1% (`tests/trip.rs`) |
| the table from aboard | the same rays without it (`grkit-exotic`'s `tests/voyage.rs`) |
| what each end sees before and after the trip | the straight light time, within the ship's radius (`labs/tests/numbers.test.mjs`) |
| 1/(1 + v) from behind, up to 1 + v ahead | v = 2 and 3 |

**Limits.** The bubble's wall is half as thick as its inside is wide in radius, the ramps last 2 seconds, and the sky, balls and colours are invented. Nobody aboard could steer it: for v > 1 no signal from the ship reaches the front wall.

## In your own page

Each lab has a page without the site's header, made for a frame:

```html
<iframe src="https://tonyxtyan.github.io/GRKit/embed/orbits/?spin=0.9&distance=6&speed=0.4&caption=on" title="Black hole orbits"
  style="width: 100%; aspect-ratio: 16 / 10; border: 0" loading="lazy" allow="fullscreen"></iframe>
```

`orbits` can be `lens` or `trip`. What follows the `?` sets the lab up. A name or value that the lab does not know is left out, and the browser's console says so.

| lab | settings |
|---|---|
| `orbits` | `speed` 0 to 0.95 (of light), `heading` −180 to 180 (degrees from straight out, 90 with the spin), `distance` 2.2 to 60, `spin` 0 to 0.98, `clock` own or far, `newton` on or off, `place` (degrees), `hole` ten, sgr or m87 |
| `lens` | `distance` 8 to 120, `light` bent or straight, `sky` stars or grid, `drift` on or off, `x` and `y` −34 to 34 (degrees, with `drift=off`), `marks` on or off |
| `trip` | `v` 0.5 to 4, `length` 10 to 30, `show` all, origin, destination or aboard, `detail` auto (the graphics card), or GRKit's own pixels: coarse, usual, fine or finest, `flow` alcubierre or natario |
| every lab | `time`, `play=off`, `theme` dark or light, `picture` stage or chart; and `on` or `off` for `buttons`, `caption`, `controls`, `advanced`, `link` |

## See it on your own computer

Needs Rust, Python 3 and Node 22, and nothing from npm.

```sh
git clone --recurse-submodules https://github.com/TonyXTYan/GRKit && cd GRKit
labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site
```

Then open `http://localhost:8000`. The checks:

```sh
cargo test --release -p grkit-web -p grkit-exotic
labs/tools/build_wasm.sh && node --test labs/tests/numbers.test.mjs labs/tests/site.test.mjs
node labs/tools/from_qmkit.mjs --sums        # QMKit's files are as they were taken
node labs/tools/check_shader.mjs             # the lens's table above; needs moderngl and numpy
node labs/tools/check_trip_shader.mjs        # the trip's
node labs/tests/browser.mjs SITE SHOTS       # real browsers; needs Playwright, which CI installs
```

## To write another

1. A lab is one file in `labs/`, called by its name. It says its settings, its simulation, its pictures and its words with `define` (`labs/kit/define.js`), and gets every number from `labs/kit/gr.js`. `labs/orbits.js` is the pattern. Add it to `labs/all.js`.
2. What it needs of GRKit goes into `crates/grkit-web`, first as a Rust module with tests and then as a function in `lib.rs`.
3. Give it a heading here, and name that heading in `GUIDE` in `labs/tools/pages.mjs`.
4. Its moving picture for the front page comes from `labs/tools/thumbs.mjs`, which writes to `labs/thumbs/`. Git ignores that folder. Made smaller, the two files go to `media/labs/` on the branch `assets-only` ([site/README.md](../site/README.md)). Until then the card shows a still.

   ```sh
   ffmpeg -i labs/thumbs/NAME.mp4 -vf scale=720:450:flags=lanczos,fps=30 -c:v libx264 -preset veryslow -crf 27 -pix_fmt yuv420p -movflags +faststart -an media/labs/NAME.mp4
   ```
