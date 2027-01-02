# The labs on the site

[tonyxtyan.github.io/GRKit](https://tonyxtyan.github.io/GRKit/#labs) has eight labs that run in the reader's own browser. This page says what each computes, how that was
checked, and how to put one in a page of your own or write another.

The physics is this library's. `crates/grkit-web` compiles the crates below to WebAssembly (450 KB, 210 KB as it travels), and `labs/kit/gr.js` calls it. No formula of general
relativity stands in a lab's own file, but for the [stellar collision](#stellar-collision), which came with code of its own. The layout, the player, the panels and the saving of films are [QMKit](https://github.com/TonyXTYan/QMKit)'s, copied from one commit
that `labs/qmkit.json` names, with a checksum for each file and the few changes written out in `labs/tools/from_qmkit.mjs`.

The menu behind the circle has **Graphics**: how finely every lab is drawn, on automatic by how fast this computer is. It changes only the drawing. [QMKit's guide](https://github.com/TonyXTYan/QMKit/blob/main/docs/demos.md#how-finely-it-is-drawn) says how it finds its level. The warp trip and the merging holes draw fewer pixels by themselves while they move and all of them once they stand still. So automatic leaves those two alone, and the menu says so.

Units: $G=c=1$, and lengths and times in units of the hole's mass M, as $GM/c^2$ and $GM/c^3$.

## Black hole orbits

Throw a ship round a hole and see where it goes. `crates/grkit-web/src/orbits.rs`.

**Why orbits stop.** Without spin the ship obeys

```math
\left(\frac{dr}{d\tau}\right)^2=E^2-V(r),\qquad V=\left(1-\frac{2}{r}\right)\left(1+\frac{L^2}{r^2}\right).
```

The part $-2L^2/r^3$ is what Newton does not have. It is attraction that grows with the sideways motion, so for r small enough more speed no longer holds the ship up. The two flat
places of V merge at $`L^2=12,\ r=6`$: the innermost stable orbit. There the least tap inwards is enough. In the lab a throw at 0.5 c from r = 6 goes round for ever. The same throw 1% slower
ends inside. The chart under the picture is √V with the ship's E across it.

**Why they do not close.** With $u=1/r$ the turn from one closest point to the next is

```math
\Delta\phi=2\int\frac{du}{\sqrt{2(u-u_1)(u_2-u)(u_3-u)}},\qquad u_1+u_2+u_3=\frac12,
```

and it is 2π only for $u_3\to\infty$. For wide orbits the excess tends to Einstein's $6\pi/p$. The lab gives both, so the reader sees how far the first term falls short: 86.6° against the
whole 141.1° for the rosette that it opens with. As u₂ → u₃ the turn grows without bound, which is the preset "Zoom and whirl".

**Method.** The path is a geodesic of Kerr's metric in Kerr–Schild coordinates, which are regular at the horizon, by `grkit-metric`'s integrator of order 8. The closest and farthest
points, the turn and the period come from the closed form in `grkit-prec`, which shares only the constants of motion with it. The speed and direction of the throw are those that an
observer hovering there measures, dragged round with the hole where it spins. The faraway time and angle are $`t=t_K-\int(2r/\Delta)\,dr`$ and $`\phi=\phi_K-\int(a/\Delta)\,dr`$.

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

Drag a hole, with or without gas round it, over an invented sky. `crates/grkit-web/src/lens.rs` and `gas.rs`, and `labs/parts/lens-view.js`, `gas.js` and `haze.js` for the pixels.

**One function is enough.** The hole does not spin and the eye hovers at rest at r, so a ray stays in the plane of the eye, the hole and the way it looks. Seen at the angle θ from the middle
of the hole, it left the sky at the angle

```math
\beta(\theta)=\pi-\operatorname{sweep}(\theta),\qquad \left(\frac{du}{d\phi}\right)^2=\frac1{b^2}-u^2+2u^3,\qquad b=\frac{r\sin\theta}{\sqrt{1-2/r}},
```

from the hole's direction. `sweep` is the angle that it turns through round the hole, an elliptic integral in closed form (`grkit-schwarzschild`). β < 0 is the other side of the hole, and β < −π has
been all the way round.

- **The black disc** ends where $b=\sqrt{27}$, at $\sin\theta=\sqrt{27}\sqrt{1-2/r}/r$. It is not the horizon. Seen from far away it is 2.6 times as wide as the horizon would be if light went straight.
- **A galaxy behind the hole does not vanish.** $\beta=0$ has a solution with $\theta>0$, and by symmetry it holds all round the hole: Einstein's ring.
- **Off the line there are two images**, one outside the ring on the galaxy's own side and one inside it on the other side. The rest are packed against the disc's edge, each pair about $e^{2\pi}=535$ times closer to it than
  the pair before.
- **Brightness.** A surface keeps its brightness, so an image is as much brighter in all as it is larger: $`\sum \frac{|\sin\theta\,d\theta|}{|\sin\beta\,d\beta|}`$. Stars are points here, and the lab draws each at its first two images with
  that brightness.

**Method.** The picture reads β from a table of 1,024 values, spaced evenly in $\ln(\theta-\theta_{\mathrm{edge}})$ because β runs away as a logarithm there. WebGL 2 does it for each pixel in single precision. Where a browser has no WebGL 2 the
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

### The gas

There is none until it is asked for. Then it reaches from the last stable orbit at 6 GM/c² out to 18, and is either a thin disc that lets no light through or a [thick one](#gas-with-a-thickness) that one sees into. Both edges can be [set](#what-can-be-set-of-the-gas), with more.

**Where a ray meets it.** The ray stays in one plane through the eye and the hole, and that cuts the disc's plane in a line through the hole. So it can meet the disc only when it has turned through $\phi_0$, $\phi_0+\pi$ and $\phi_0+2\pi$, where

```math
\tan\phi_0=\frac{\mathbf n\cdot\mathbf h}{\mathbf n\cdot\mathbf a},\qquad \frac{d^2u}{d\phi^2}=3u^2-u,\qquad u=\frac1r,
```

$\mathbf n$ being the disc's axis, $\mathbf h$ the direction of the hole and $\mathbf a$ the direction across it in which one looks. Light from the far side has turned through less than a half turn when it comes over the top of the hole: that is the arch. The second crossing shows the underside, below
the hole, and the third a line at the edge of the black disc. The ways of all rays are laid down once for a distance in a table of $u\sin\theta$, 1,024 rows by θ and 768 columns by φ, by the Taylor series of the equation. The shader reads it at most three times for a pixel.

**Shift and light.** Gas on a circular orbit has $u^t=(1-3/r)^{-1/2}$ and $\Omega=r^{-3/2}$, so with the light's angular momentum λ about the axis, over its energy,

```math
g=\frac{\nu_{\mathrm{seen}}}{\nu_{\mathrm{sent}}}=\sqrt{\frac{1-3/r}{1-2/r_{\mathrm{eye}}}}\;\frac1{1-\Omega\lambda},\qquad T\propto F^{1/4},\qquad I\propto(gT)^4,
```

F being the flux of an evenly fed disc (Novikov and Thorne, in the closed form of Page and Thorne; `grkit-render`). By Liouville's theorem a black body of temperature T is seen as one of gT, and that gives the colour. The brightness is that of light of all colours together. By visible light
alone gas half as hot would be less than a hundredth as bright, and the picture would be left black there.

| Claim | Check |
|---|---|
| the ways, row by row | `grkit-schwarzschild`'s closed form for the angle between two radii: 1e-14 in 1/r, less close to the shadow's edge (`crates/grkit-web/tests/gas.rs`) |
| crossings out of the table, all three orders | GRKit's closed form for discs of spinning holes (`kerr::disc::Path`) at no spin, 16,000 crossings from 8 to 120 GM/c²: radius within 3e-4 GM/c² for half, 2.4e-3 for 99%, 1.1e-2 at worst (there) |
| shift | the same library's two four-velocities: 8e-4 from 8 GM/c², 9e-5 from 15 on (there) |
| the shader | light followed by Runge and Kutta's rule in JavaScript, four views, 9,000 pixels each: radius within 1.6e-3 GM/c² and shift within 4.3e-5 for 99%, none on the wrong side of an edge (`labs/tools/check_shader.mjs`) |
| gas seen from straight above, and the bluest and reddest from the side | a quadrature, and $g$ for light along the orbit (`labs/tests/numbers.test.mjs`) |

**Invented** are how hot the gas is, and with it the colours, and the clumps. Real gas there would shine in the ultraviolet or in X-rays. Each clump goes round at the speed for its own radius, 12 GM/c³ in a second of the lab's, and all are shown where they are at one moment, as if
their light took equally long to the eye. The steady light of the disc does not depend on that. Gas that falls in from the inner edge is left out. [The first-person flight](https://tonyxtyan.github.io/demo_GRKit_first_person/) has gas from a simulation round a spinning hole instead.

### What can be set of the gas

A tab of its own has these, and the merger has most of them too (`labs/parts/gas-settings.js`):

- **Where it is.** The disc begins at 6 to 16 GM/c² and ends at 8 to 40. It can't begin closer in, where no circle is stable: gas there falls, and the formula for the disc's light stops. A disc that begins further out is the same one with its inner part taken away, and no colder for that. The hottest gas is then the hottest that is left. In the
  merger the small discs fill 30 to 100% of the room that the tides leave them, and never more. The wide ring ends at 1.3 to 3 times where it begins, and the gap inside of it is not for choosing. Either can be left out.
- **How dense a thick one is**, as the share of light that comes straight through: $e^{-\tau}$, with τ from 0.1 to 10.
- **How it glows.** The temperature of the hottest gas, 1000 to 40,000 K, sets the colours. The brightness is set apart from it, as an exposure is, because light as $T^4$ would go by a factor of 2.6 million over that range.
- **Clumps**, from none to twice as strong as usual. Smooth gas is about as bright as clumpy gas on the whole.
- **Inclination**, the first of them. In the lens it is the angle between the disc's axis and the line of sight, 0 for a disc that is seen face on and 90° for edge on, and the disc can also be turned in the picture. In the merger it is the angle [of the gas against the orbit](#gas-that-is-inclined), and the eye has settings of its own.

| Claim | Check |
|---|---|
| a disc that is cut is the same one | its table against the whole disc's: light to 1e-4, shift to 1e-3 (`crates/grkit-web/tests/gas.rs`), and ray by ray (`labs/tests/numbers.test.mjs`) |
| turned in the picture, and from below | the same rays turned, and mirrored, to 1e-6 (there) |
| density, clumps and exposure | the depth along a ray goes as the density, without clumps it is the same all round, and twice the exposure is twice the light (there) |
| the cards with other settings | the same checks as below and [above](#the-gas), with some of their views set otherwise: wide, narrow, smooth, dense, faint, inclined and seen from below. For the lens light is within 8.9e-3 and what is let through within 1.9e-2 for 99% of the pixels in the worst of these (`labs/tools/check_shader.mjs`, `check_merger_shader.mjs`, `check_merger_gpu.mjs`) |

### Gas with a thickness

The same gas in a layer that one sees into, for both labs (`labs/parts/haze.js`, and `gather` in `crates/grkit-web/src/gas.rs`). It is meant to look like the disc in GRKit's film of a flight through one ([`camera_path`](../crates/grkit-render/examples/camera_path/)). The film's gas comes out of a simulation with magnetic fields round a hole of
spin 0.9. This one is laid out by hand, so that it can be had round any hole, and round two.

**How it lies.** With z the height over the plane, r the distance from the hole and H = hr the scale height, h being set from 5% to 35%, there is

```math
\rho\;\propto\;\frac{e^{-z^2/2H^2}-e^{-9/2}}{H}\;\times\;\text{clumps}^{3/2}\;\times\;\text{edges}
```

of it up to z = 3H. It is thinned out towards both edges of the disc. Straight through the layer, where neither clumps nor edges change it, the optical depth is 1 unless it is set otherwise. Above and below the plane it goes round at the $\Omega$ of the plane at the same r.

**What a ray gathers.** The gas is grey and in equilibrium: it swallows a share of the light and gives out as much as a black body does for that, $S=(gT)^4$ with T that of the thin disc at the same r. Along the bent ray, back from the eye,

```math
\frac{dI}{d\tau}=S-I,\qquad d\tau=\rho\,\nu_{\mathrm{gas}}\,d\lambda,\qquad \nu_{\mathrm{gas}}=-k\cdot u_{\mathrm{gas}}.
```

$\nu\,d\lambda$ is the length of the way for somebody who goes along with the gas, so that motion and gravity count in the depth as well as in the light. Round one hole $d\lambda=r^2d\phi/b$, and the gas at the latitude β has $u^t=\big((1-3/r)(1+\sin^2\!\beta/(r-3))\big)^{-1/2}$, in units of GM/c². Round two holes
$d\lambda=dt/k^t$, with $k^t$ from the metric of both. The colour is that of a black body as hot as the gathered light is on the whole. A layer without height that lets nothing through is the thin disc.

**How it is summed.** In the lens the table of the ways gives r for each angle, and a ray is looked up every 0.04 radians about the hole or every 2.5% in r, wherever it is in the layer, and 8 to 32 times each time it goes through, or up to 55 in the widest disc. Each pixel looks at other places between two such steps than its neighbours do (interleaved gradient noise), because what a sum of a few samples misses would otherwise show as contour lines in the gas. Without a graphics card it is half as many while things move. In the merger each step of a ray that comes near the layer is looked up at four points on the cubic through its ends, until less than 1% is let through. The cards take the metric once for these four, in the middle of the step, and GRKit for each. The clumps are laid down as a map once for a picture, which the cards read instead of adding 48 of them up at every point. Thick gas is smooth, so that with WebGPU what it gives is read off between rays like the sky.

A picture that takes the card longer than 14 ms gets fewer pixels while things move, in both labs, and all of them once it stands still. On Mesa's software renderer the thick disc takes the lens 2.5 times as long as the thin one, and the merger 1.5 times as long as no gas. At the black disc's edge the gas comes again in rings much thinner than a pixel, so there the lens follows eight rays for a pixel of the thick disc, from its near side to its far side: 90% of those pixels are within 6 of 255 of the average of 36 smaller pixels in each, and within 37 with one ray. That costs about a seventh more.

| Claim | Check |
|---|---|
| the lens, by the card | Runge and Kutta's rule for the ray and the transfer, each clump for itself and the frequency from u·u = −1, four views from 9 to 110 GM/c²: within 1.6e-4 and 3.5e-4 for half of the pixels on it seen from outside, for light, over that of the hottest gas, and for what is let through. For 99% it is within 1.0e-2 and 9.1e-3, and for an eye among the gas 2.8e-2 and 1.4e-2 (`labs/tools/check_shader.mjs`) |
| that this is the sampling, and not the formulas | with eight times as many samples 5.8e-3 and 5.5e-3 for 99% (there) |
| two holes, in double precision | the general integrator with all ten components, the transfer as three more equations of it, two binaries, three views each: 503 rays through gas: light within 5.4e-5 for half and 4.1e-4 for 95%, what is let through 4.8e-4 and 6.5e-3. With gas inclined by 63°: light 1.9e-5 and 7.2e-4, what is let through 3.0e-4 and 7.7e-3 (`crates/grkit-web/tests/gas.rs`) |
| two holes, by WebGL 2 and by WebGPU | GRKit's rays with steps three times finer, nine views each: for 99% light within 1.1e-2 and 2.4e-3, what is let through 4.6e-2 and 5.2e-2, colour within 5 and 6 of 255 (`labs/tools/check_merger_shader.mjs`, `check_merger_gpu.mjs`) |
| the depth of the layer | a sum straight through it: 1 to 1e-4 (`crates/grkit-web/tests/gas.rs`), and seen from above, slanted as the light goes for the gas, to 2% (`labs/tests/numbers.test.mjs`) |

**Left out** are light that is scattered, and any reason for the height: nothing holds this gas up.

**Limits.** No spin, and an eye at rest. The sky and its colours are invented, and are drawn as without the hole: at rest at r everything would be raised in frequency by $1/\sqrt{1-2/r}$, 2.6% at 40 GM/c². Images beyond the second
are in the picture of the galaxies and clouds, but not among the stars.

## A warp trip

One trip by warp bubble from rest to rest, in four windows: from the origin, from the destination, and ahead and astern from the ship. Over them a strip has the whole way from the side. `crates/grkit-web/src/trip.rs`. The scene, the metric and the derivations are those of
[exotic-views.md](exotic-views.md) §4. The metric is prescribed and the matter solved for ([warp.md](warp.md)): a toy, and no plan for a ship.

**Three facts that the windows show**, all from light going at 1 outside the bubble:

- **From the origin** a ship that leaves at v is seen slowed by 1/(1 + v), whatever v is. It seems to go at v/(1 + v), always less than light.
- **From the destination**, for v > 1, nothing is seen of the trip while it lasts. Light sent ahead on the way cannot leave through the front wall until the bubble slows down. So the ship is there while light from before the start is still coming in, and is
  seen twice: here, and waiting at the origin. The ship is never seen to leave. The old image ends when the light arrives that the bubble had run over.
- **From aboard**, ahead, the destination's clock runs at up to 1 + v. Astern, for v > 1, light from behind does not catch up, and the last of it fades to nothing.

**The ship** has a pointed gold bow, a ring of lit windows, arrowheads on its side that point forwards, a wider drive, four swept fins and a ring of lamps astern (`crates/grkit-exotic/src/hull.rs`; the shape and the ink are invented). It fits into a ball of radius 0.9 in the flat inside of the bubble, so a ray that meets it
is straight there and the meeting is a closed form, a quadratic for each cone and a plane for the stern and for each pair of fins. What the windows show of it is bent by the wall, and each part is as old as its own light. From aboard it is left out: the eye is at its middle.

**From the side** there are two pictures, either, both or none, of the same stretch of the way, from an eye beside its middle. Both are rays through the bubble, as in the windows. The stars and clouds of the films are rolled by 32° about the path in this lab, so that their band lies behind it (`ROLL` in `paint.rs`); the grid is not.

- **As it is now** takes the light's delay off. A ray in the direction $d$ is asked for at the time $t+D/d_y$, with $D$ the eye's distance from the path: unbent, its light passes the path at $t$. So the ship is seen with the clock $t$, to 0.35 s. Its picture runs ahead of its place, which a mark over the strip has, by
  up to some $v$ light-seconds, as the bubble carries light along before it lets it go. The eye stands so far off that $v\cos\theta\le0.7$ for light from all along the way ($\theta$ from the way ahead), since none would get out towards it for $v\cos\theta\ge1$.
- **As it is seen there** leaves the delay in, for an eye as far off as half the way and 3 more, which looks 90° wide. While the bubble cruises, $p\,(1-v\cos\theta)$ is kept along a ray, with θ from the way ahead, so the ship's light comes with $1/(1-v\cos\theta)$ times its frequency, and for $v>1$ only from $\cos\theta<1/v$. The ship is seen waiting, and then comes up out on the
  path, blue. For v = 4 over 24 that is some 5 light-seconds out, and for a moment the old light still shows it waiting. From there it goes on, and redder. Without a bubble a second image would run back to the origin. Here it is the bubble's alone, dark, and with no ship in it.

**From aboard: the shift and the angles.** Inside, light from straight ahead has $1+v$ times its frequency and from straight behind $1-v$ times, or none comes for $v\ge1$. The camera's field of view is a choice, one for all four windows, and does not change on the way. What changes is which part of the sky falls into it, and
the rings say which: each is the circle of the sky at the angle written on it from the line of flight, where the bent light brings it, and the dotted one is where it would be without the bubble. Those that don't fit into the window whole are left out. In Alcubierre's flow $\beta=vf(r)\hat x$ a ray followed back from the middle runs along the radius, and the wall's pull
$-\nabla(\beta\cdot p)=-vp_xf'(r)\hat r$ is along it too. So ahead it changes the frequency and hardly the direction: what is seen at 45° lies at 45.4° for $v=0.8$. An ordinary ship at that speed would see there what lies at 102°, by $\tan(\theta/2)=\sqrt{(1+v)/(1-v)}\,\tan(\theta'/2)$.
This one is at rest in the space around it. Astern, where light lingers in the wall, the directions change by up to some 30°. Natário's flow has parts across the ray and turns the sky ahead the other way from an ordinary ship, 45° to 29.5° for $v=2$.

**How the shift is painted** is a choice: the hue that a blackbody would have, as bright as at rest (the usual one; below 1000 K it fades, and is black from 350 K down); hue and brightness, as an eye would have it, where a shift by 3 is a factor of hundreds and most of the trip is too dark or too bright; a colour that stands for the ratio, in the scale
of SRKit's labs; or nothing. Each but the second says in the window that it isn't what is seen.

**The chart** has time across and the axis of the flight up, for the two ends or for the ship. The ship floats in flat space that goes with it, its clock reads $t$, and its own space puts a place at $X=x-x_s(t)$. There light on the axis goes at

$$\frac{\mathrm{d}X}{\mathrm{d}t}=\pm1-v\,(1-f).$$

For $v>1$ a ping sent ahead comes to a stand where $f=1-1/v$ and stays there until the bubble slows down (`Warp.horizon` in `lean/`), and the echo of one sent astern, which goes at $1-v<0$ outside, falls behind. So no ping sent while the ship outruns light comes back before it has slowed below it. Mirrors stand where the eyes do along the axis, 5 beyond
each end. Flashes that the destination sends arrive $1+v$ times as often. The chart can also be made of the ship's radar, which puts an event half way between ping and echo and half that time away. On the axis every event has one ping and one echo in the end, so this chart covers the whole trip, but
nobody aboard can draw it before the trip is over. The ends' clocks, written along their lines, all but stand still in it for the time in which pings wait in the wall. `Voyage::beam` follows the light forwards.

**Method.** Each pixel is a ray followed back through the bubble's wall, by the steps of `grkit-exotic`'s `voyage`. The graphics card does that for every pixel of the screen (`labs/parts/trip-view.js`), in single precision, with GRKit's sky, stars and colours in its textures. Where a card is slow it draws fewer pixels while the trip plays or is dragged, down to a sixteenth, and the clock is never slowed down for them. Once nothing has moved for 0.15 s it works out every pixel of the screen, strip by strip. GRKit
follows the same rays in double precision in a worker, for a small picture of each window: the clocks in the captions and in the panel come from that one. Without WebGL 2, or when the reader asks for it under Advanced, the lab shows GRKit's own pixels. Without WebGL 2 these too are as many as the device manages while the trip plays, and get finer by steps once it stands still, as long as a step takes less than about 1.5 s. There the views from aboard use a table of 721 crossings of the wall instead of one for each pixel (`Voyage::aboard`), and go back to a
real crossing where two rows of the table differ too much.

**The shader's error.** `labs/tools/check_trip_shader.mjs` runs the lab's shader without a browser and compares 90 windows with GRKit's rays in double precision and steps four times finer: four trips, one with Natário's bubble, in six views at three times, and eighteen with other fields of view and other ways to paint the shift, each of 240 × 135 pixels. In the worst window:

| | Alcubierre's bubble | Natário's |
|---|---|---|
| pixels that end on another body | none | 0.01% |
| direction, for 99% of pixels | 5.8e-5 rad | 5.1e-4 rad |
| time at which the light left | 1.8e-4 s | 9.3e-3 s |
| frequency | 1.0e-4 | 1.8e-4 |
| colour | 3.5 of 255 | 2.2 of 255 |

As with the lens this is Mesa's software renderer, and that a real card does as well is inferred.

| Claim | Check |
|---|---|
| clocks and frequencies in the four windows | a second engine that knows only the metric and Hamilton's equations: 0.02 s and 1% (`tests/trip.rs`) |
| the side view of now | the ship in sight at 13 times of four trips, v = 0.8 to 4, with its clock within 0.35 s and its picture no more than $1.15v+0.1$ ahead of its place (`tests/trip.rs`) |
| the ship from the side | $1/(1-v\cos\theta)$ to 1e-3 for each of its rays at cruising speed, for v = 0.8, 2 and 4, and its time of leaving by straight light to 2 s, as the bubble carries light along before it lets it go (`tests/trip.rs`) |
| the table from aboard | the same rays without it (`grkit-exotic`'s `tests/voyage.rs`) |
| what each end sees before and after the trip | the straight light time, within the ship's half length (`labs/tests/numbers.test.mjs`) |
| 1/(1 + v) from behind, up to 1 + v ahead | v = 2 and 3 |
| where a ray meets the ship | a walk along 1500 rays in steps of 0.0002, which knows only its outline (`hull.rs`) |
| the flashes in the chart | the same light as a ray followed back, its time of leaving to 2e-4 s and its frequency to 1% (`grkit-exotic`'s `tests/voyage.rs`), and a sum of their own in JavaScript to 0.02 s |
| no echo while the ship outruns light | v = 1.5, 2 and 4, 50 pings each way (`tests/voyage.rs`) |
| the angles at 45° | the rays by Hamilton's equations for the metric (`tests/voyage.rs`) |

**Limits.** The bubble's wall is half as thick as its inside is wide in radius, the ramps last 2 seconds, and the sky, balls, ship and colours are invented. The ship is 1.5 light-seconds long, to be seen at all. Nobody aboard could steer it: for v > 1 no signal from the ship reaches the front wall.

## Two black holes merge

Two holes from their last rounds to the one that is left: what an eye near them sees, the orbit from above, and the wave on the Earth, all on one slider of time. `crates/grkit-web/src/merger.rs`, on top of
`phenom_d.rs` and `coalescence.rs` in `grkit-methods` ([methods.md](methods.md) §10 and §11).

**What is known in which way.** No formula covers a merger, so the lab puts four kinds of knowledge together, and says which is which:

| Part | From |
|---|---|
| the wave up to about the last round | post-Newtonian theory, with a few terms of higher order fitted to simulations |
| the last round and the peak | a formula fitted to simulations of the full equations (IMRPhenomD) |
| the last hole's mass and spin | fits to simulations; its pitch and fading are then exact, from perturbed Kerr holes |
| the sky, holes more than 10 GM/c² apart | the fields of two holes added up: approximate, off by an eighth of the curvature at 10 GM/c² |
| the sky, closer than that and until 30 GM/c³ after the peak | the same, joined by hand: an illustration, and no solution of Einstein's equations |
| the sky after that | Kerr's solution, exact |
| where there is gas | orbits round each hole as if it were alone, and published rules for how far tides and the gap reach: a picture, [below](#gas-round-two-holes) |
| the dotted wave | data: SXS:BBH:0180 and SXS:BBH:0305, thinned out, CC BY 4.0 ([attribution](../crates/grkit-methods/data/sxs/ATTRIBUTION.md)) |

**Why it chirps.** The orbit loses the energy that the waves carry off. With the chirp mass $\mathcal M=(m_1m_2)^{3/5}/(m_1+m_2)^{1/5}$, at leading order

```math
\frac{df}{dt}=\frac{96}{5}\pi^{8/3}\mathcal{M}^{5/3}f^{11/3},\qquad h=\frac4D\mathcal{M}^{5/3}(\pi f)^{2/3},
```

so pitch and loudness run away together. The mass sets the scale of everything: twice the mass is half the pitch and twice the time. At the distance D all times are longer by 1 + z, so the pitch gives (1 + z)M and not M. The lab takes masses as they are at the holes,
and the redshift from the distance (flat universe, Planck 2018).

**Which side it is seen from matters.** The observer gets $`h_+-ih_\times=\sum_m h_{2m}\,{}_{-2}Y_{2m}(\iota,\phi)`$, so h₊ goes as $(1+\cos^2\iota)/2$ and h× as cos ι. From the side the wave is half as strong as from above and swings one way only. The lab draws the wave on the same scale from every side. The strain is what a detector gets that lies best for h₊.

**What is live, and what is not.** The lab says this beside its picture, where nobody has to open anything to see it. The bending of the light and the wave are worked out while one watches, for whatever masses, spins and place of the eye are set. The holes can be changed in the middle of
their fall: the moment stays as far from the peak as it was. The space round two holes is approximate, their two fields added up, and that is worst near the merger. It is not numerical relativity: nothing here solves Einstein's equations.

**Method.** The signal is worked out once for each choice of masses and spins, in about 40 ms. For the sky rays are followed back in time past both holes, which move meanwhile, by steps of fourth order, each a share of the way to the nearer hole: 20%, or 10% or 30% if one chooses. The graphics card does that in
single precision, with fewer pixels while it moves where the card is slow, as for the trip.

- **By WebGPU** (`labs/parts/merger-gpu.js`) where the browser has it. While the picture moves a net of rays 4 pixels apart is followed first. Where four neighbours in a row or column of the net miss a parabola by less than 0.001 rad, and none of the sixteen round a cell ended in a hole, the pixels of the cell are read off
  by a cubic. Every other pixel, that is those round the holes, gets a ray of its own. That comes to a quarter or a third of a ray a pixel. Once nothing moves every pixel gets its own. The pixels come back to the page as numbers,
  one picture later, because a canvas of WebGPU's own shows nothing in a browser without a graphics card, and then nobody could test it.
- **By WebGL 2** otherwise (`labs/parts/merger-view.js`), a ray for each pixel. A browser that has WebGPU and fails at it goes on with this one.

Where there is no WebGL 2 GRKit follows the same rays in double precision in a worker, coarsely while it plays and finer by steps once it stands still. The light that arrives at a moment passed the holes
when they sent out the part of the wave that is marked then: it is reckoned from r = 3 GM/c², where light can go round.

| Claim | Check |
|---|---|
| the signal | LALSimulation, the detectors' own software, 12 binaries: amplitude 0.1%, phase 0.07 rad (`tests/phenom.rs`) |
| | thirteen SXS runs, below |
| how the pitch rises with time | the post-Newtonian series for the time between two frequencies, a third form of it, 1% (`labs/tests/numbers.test.mjs`) |
| the strain, its two parts from four sides | the quadrupole formula with its first two corrections, 3% (`labs/tests/numbers.test.mjs`) |
| distance between the holes and their speed | Kepler's third law with its first correction, 2% and 6% (there); the horizons of two SXS runs, 0.6 GM/c² (`tests/coalescence.rs`) |
| the last hole | Scheel et al. 2009 for equal masses, 0.1%; Berti, Cardoso and Will's formula for the ring, 3% |
| the energy | the power summed up over 12 rounds and the binding energy that was lost before, against the mass that is gone, 5% |
| GW150914 (35.6 and 30.6 Suns at 440 Mpc) | the published last mass and spin, energy and greatest power, within their errors (`crates/grkit-web/tests/merger.rs`): 3.70e56 erg/s here, 3.6 (+0.4 −0.4) there |
| GW151226, GW170729, GW190814 | the published last mass, within its error |
| rays | the general integrator through the same metric (`tests/coalescence.rs`) |
| the last hole's disc, seen from straight above at 20 to 120 GM/c² | the photon orbit without angular momentum, 0.06% (`tests/coalescence.rs`) |
| redshift | astropy, and small steps written apart |

**Against simulations.** Mismatch of the (2, 2) modes over the last eight rounds and 50 GM/c³ of ringdown, all frequencies counting the same (`tools/sxs/compare_phenom.py`, on the lab's own module):

| SXS:BBH | mass ratio | spins | mismatch | phase, worst | last mass, and the fit | last spin, and the fit | energy in (2, ±2) |
|---|---|---|---|---|---|---|---|
| 0180 | 1 | 0, 0 | 1.6e-4 | 0.06 rad | 0.9516, 0.9516 | 0.6864, 0.6864 | 98.8% |
| 0305 | 1.22 | +0.33, −0.44 | 4.3e-5 | 0.02 | 0.9520, 0.9520 | 0.6921, 0.6875 | 98.0% |
| 0154 | 1 | −0.80, −0.80 | 1.4e-4 | 0.04 | 0.9665, 0.9664 | 0.4269, 0.4270 | 98.6% |
| 0155 | 1 | +0.80, +0.80 | 4.4e-4 | 0.06 | 0.9112, 0.9109 | 0.9075, 0.9076 | 98.4% |
| 0169 | 2 | 0, 0 | 6.1e-4 | 0.12 | 0.9612, 0.9612 | 0.6234, 0.6235 | 94.0% |
| 0045 | 3 | +0.50, −0.50 | 3.2e-3 | 0.22 | 0.9624, 0.9620 | 0.7410, 0.7296 | 87.3% |
| 0036 | 3 | −0.50, 0 | 9.3e-4 | 0.13 | 0.9772, 0.9770 | 0.3163, 0.3190 | 88.3% |
| 0056 | 5 | 0, 0 | 1.1e-3 | 0.15 | 0.9824, 0.9823 | 0.4166, 0.4165 | 82.1% |
| 0166 | 6 | 0, 0 | 9.7e-4 | 0.14 | 0.9855, 0.9854 | 0.3725, 0.3725 | 80.2% |
| 0063 | 8 | 0, 0 | 8.5e-4 | 0.12 | 0.9894, 0.9894 | 0.3067, 0.3070 | 77.5% |
| 1419 | 8 | −0.80, −0.80 | 6.1e-4 | 0.11 | 0.9929, 0.9927 | −0.2763, −0.2834 | 74.5% |
| 1107 | 10 | 0, 0 | 1.0e-3 | 0.12 | 0.9918, 0.9918 | 0.2605, 0.2609 | 76.0% |
| 0303 | 10 | 0, 0 | 8.5e-4 | 0.10 | 0.9918, 0.9918 | 0.2606, 0.2609 | 75.9% |

The first two are the shipped runs, compared over a longer stretch by `tests/phenom.rs`. Some of these runs went into the making of the model, so for them this tests the code and not the model.

**The shaders' errors.** `labs/tools/check_merger_shader.mjs` runs the shader for WebGL 2 without a browser and compares 20 skies (four binaries, up to ten to one and spins of 0.85, at five times) with GRKit's rays in double precision and steps three times finer. In the worst of them:

| | |
|---|---|
| pixels that are black in one and sky in the other | none of 6,144 |
| direction, for half of the pixels | 3.2e-5 rad |
| direction, for 99% of pixels | 2.6e-4 rad |
| colour, for 99% of pixels | 5.6 of 255 |

`labs/tools/check_merger_gpu.mjs` does the same for WebGPU, on Dawn, which is what Chromium uses for it. It takes five other binaries (1:1 without spin, 1.16:1 with +0.3 and −0.4, 2:1 with +0.85 both, 5:1 with −0.6 and +0.7, 10:1 with +0.85 and −0.85), each at five times, from 20 to 120 GM/c² away and with views from 17° to 77° wide. Worst of the 25:

| steps | half of the pixels | 99% of pixels, a ray for each | 99% of pixels, with the net | on another end |
|---|---|---|---|---|
| 30% of the way to the nearer hole | 9.2e-5 rad | 1.1e-3 rad | 1.1e-3 rad | none |
| 20%, the usual | 3.3e-5 | 3.0e-4 | 3.0e-4 | none |
| 10% | 1.6e-5 | 7.6e-5 | 7.0e-5 | none |

The 30% and 10% were tried at two of the five times. In colour 99% of the pixels are within 6 of 255. `labs/tests/browser.mjs` has Chromium draw one still sky by WebGPU and by WebGL 2 on its software renderer and compares the two. The rest of 1%, close to a disc's edge where neighbouring rays part, is not bounded by this. Both are Mesa's software renderer, and that a real card does as well is inferred. How many pictures a second a real card makes has not been measured.

### Gas round two holes

**There is probably none.** Pairs of some tens of Suns are expected to have lost their gas long before they merge ([Zhang et al. 2016](https://arxiv.org/abs/1604.02537) argue it for GW150914), and the lab says in the picture that its gas is added. It may be there for the pairs of some million Suns that LISA is to
hear. In units of GM/c² those look the same. `crates/grkit-methods/src/gas.rs`. There is none until it is asked for, as thin discs or as thick ones.

**Where gas can go round.** Three discs, in the plane of the orbit unless they are [inclined](#gas-that-is-inclined):

- **One round each hole**, from that hole's last stable orbit to where the other one's tides tear gas away. That is taken as 0.9 of the Roche lobe (Frank, King and Raine), with Eggleton's formula for the lobe, q being the hole's mass over the other's and d the distance between them:

```math
\frac{r_{\mathrm{out}}}{d}=0.9\,\frac{0.49\,q^{2/3}}{0.6\,q^{2/3}+\ln(1+q^{1/3})}.
```

  As d shrinks so does the disc, until the edge reaches the last stable orbit and nothing can go round any more. For equal holes without spin that is at d = 8.8 GM/c². In simulations with gas in full general relativity these discs go at about 8.7
  ([Paschalidis et al. 2021](https://arxiv.org/abs/2102.06712)). With spins of 0.8 along the orbit they last to 4.3, and against it only to 12.4.
- **A ring round both**, outside a gap twice as wide as the holes are apart, as simulations find it ([Noble et al. 2012](https://arxiv.org/abs/1204.1073)). Its edge stays where it was when the lab begins. Gas drifts inwards in a time of about $r^{3/2}/(1.5\,\alpha\,(H/r)^2)$, which is 80,000 GM/c³ at r = 25 GM/c² for
  α = 0.1 and a disc a tenth as thick as it is wide, and the holes fall together in 1,400. So the last hole has no gas near it, and the ring is left behind. A thinner disc would have been left behind further out, and not be in the picture at all. Where the ring ends, at twice its inner radius unless it is set otherwise, is only the picture's.

**Motion and light.** Gas goes round its own hole at $\Omega=\sqrt m/(r^{3/2}+a\sqrt m)$ and is carried along with it, the two velocities added as in special relativity. The shift is $g=(p\cdot u_{\mathrm{eye}})/(p\cdot u_{\mathrm{gas}})$ with both four-velocities in the metric of both holes, at the
time when the light set out. What comes through the ring is shared between the holes by their masses, so the disc of a hole of mass m has the flux $f(r/m)/m$, f being Novikov and Thorne's for its spin, and the ring has $3/(8\pi r^3)$, the same law far from any inner edge.

**Method.** The thin discs are flat and let no light through. The thick ones are as [above](#gas-with-a-thickness), thinned out from each disc's edges, so that a small one fades away as the tides close in on it. For the thin ones, a ray that goes through the plane of the orbit in a step is brought back onto it by the cubic through both ends of the step. If there is gas at that place and time the ray ends there. With WebGPU flat gas is never read off between rays, and nor is sky close by, so a moving picture takes between a third and four fifths of a ray a pixel instead of a quarter to a third.

| Claim | Check |
|---|---|
| crossing and shift in the metric of both holes | the general integrator with all ten components and two whole four-velocities, two binaries at four times, 2,816 rays: radius within 7e-5 GM/c² for half and 4.4e-3 for 95%, shift 2e-6 and 3.2e-5, and no ray ends elsewhere (`crates/grkit-web/tests/gas.rs`) |
| the same with gas that is inclined by 52° and by 132° | the same integrator, 1,408 rays each: radius within 6.3e-5 GM/c² for half and 5.5e-4 for 95%, and 1.7e-4 and 7.0e-3; shift 4.9e-7 and 3.1e-6, and 1.5e-6 and 3.3e-5; none ends elsewhere (there) |
| the same round one spinning hole | a ring put round the last hole for the test, against the closed form for Kerr discs, 7,200 rays of which 3,309 end on it: radius 2.7e-6 and, for 99%, 3.6e-5, shift 1.8e-7 and 2.1e-6, none elsewhere (there) |
| the WebGL 2 shader, nine views | GRKit in double precision: worst view 0.05 GM/c² in radius and 1.6e-4 in shift for 99%, at most 0.02% on another end, six of the nine with gas that is inclined (`labs/tools/check_merger_shader.mjs`) |
| WebGPU, nine other views | the same: 1.0e-2 GM/c² and 3.4e-5 for 99% of 9,355 pixels on gas, at most 0.02% on another end, with the net as without (`labs/tools/check_merger_gpu.mjs`) |
| which hole still has gas | the formulas written apart (`labs/tests/numbers.test.mjs`) |

#### Gas that is inclined

All three discs can be inclined by one angle i against the orbit, about an axis x in its plane that stays where it is. Each small disc then lies in a plane through its own hole and the ring in one through the middle, all with the normal $(0,-\sin i,\cos i)$. At i = 180° the gas is in the plane of the orbit again and goes round the other way.

A hole's spin stands upright on the orbit, so only its part along the gas's own axis is taken to count: $a\cos i$ stands for a in the last stable orbit, in Ω and in the flux f. That is right at 0° and 180° and, between them, to first order in the spin.

**What real gas would do.** Discs like these don't stay as they are. The pull of the other hole and the dragging of space round a spinning one turn their planes slowly round, more slowly further out, and a disc warps or even tears. None of that is in the lab. Nor is it known that they would be inclined alike.

**Method.** A ray can meet three planes in one step, and ends at the first of them where it finds that plane's own gas. Each place is found by false position along the cubic, with the holes going on meanwhile.

**Left out:** streams from the ring to the holes, gas that plunges, heat from the tides and at the gap's edge, the pull of the other hole on a small disc's orbits, and the kick and the lost mass at the merger. Invented are how hot the gas is, so its colours, and its clumps.

**Limits.** The orbit is a circle and the spins stand upright on it, so nothing wobbles. The sliders stop at spins of 85% and at ten to one: the model is meant for up to 18, but its one pair of modes says less and less there. Because of that the power is too low by about a quarter at ten to one, while the mass that is sent out in all comes
from the fit and is not. GW190814's lighter body may have been a neutron star; here it is a hole. Merger, inspiral and ringdown are names by convention: here the merger lasts from the frequency of a test body's last stable orbit, $GM\omega/c^3=2/6^{3/2}$, to 10 GM/c³ after the peak. The horizons from above are those of single holes at rest, drawn where the metric has them. The common horizon forms a little before the peak in simulations, and
is drawn from the peak on. The sky and its colours are invented, and shown without a shift in frequency.

## Gas round two black holes

What gas does that two holes pull at: bodies that only fall, seen from straight above. `crates/grkit-web/src/falling.rs`, on top of `falling.rs` and `nested.rs` in `grkit-methods` ([methods.md](methods.md) §13), and
`labs/parts/fall-gpu.js` for a graphics card. The merger lab lays its gas out by published rules. Here its motion is computed.

**Which pulls count.** With both masses together 1, d the distance between the holes and r that from a hole of mass m or from the middle:

| Pull | Size | |
|---|---|---|
| the other hole's tide, at the edge of a small disc, r = 0.34 d | $2(m'/m)(r/d)^3$ = 8% of the hole's own pull | shapes the small discs and ends them |
| both holes, on the ring at r = 2 d | $3m_1m_2(d/r)^2(\tfrac14+\tfrac34\cos2\phi)$: 5% on the average, 19% at most | clears the gap |
| the gas's own | its mass is the feeding rate times the time to drift through, $10^{-10}$ to $10^{-8}$ of the hole's for a million Suns at a tenth of the Eddington rate (α = 0.1, height over radius 0.1 to 0.01, out to 50 GM/c²) | none: each hole pulls at the other one's gas, but disc does not pull at disc |

**Gas that only falls** has no pressure and no friction. Each body is on a geodesic of its own, by Hamilton's equations in the plane of the orbit. Streams pass through each other where real ones would end in a shock.

**Space round two holes.** Near one hole the other one's field is almost even, $\Phi=m'/d$, which slows clocks and stretches rulers by 3% at d = 16. Adding up two fields, as the merger lab does for its light, leaves that out of the
hole's own pull, and an error of Φ is as large as the tide. So each hole is put into the field of the other one. In isotropic coordinates

```math
\psi=1+\sum_k\frac{m_k^\psi}{2r_k},\quad N\psi=1-\sum_k\frac{m_k^N}{2r_k},\qquad m^\psi=\frac{m}{1+\Phi/2},\quad m^N=\frac{m\,(1-\Phi/2)}{(1+\Phi/2)^2},
```

with a Lorentz transformation for each hole's motion as somebody at rest beside it sees it. Round one hole it is exact, at rest or moving. Its first order is that of post-Newtonian theory.

| Claim | Check |
|---|---|
| it solves Einstein's equations better | the Ricci tensor over the whole curvature at 5 Gm/c² from either of two equal holes: 0.0011 at d = 15.9 and 0.0005 at 24.2, so it falls as $d^{-2.1}$. For two fields added up 0.023 and 0.012 (`crates/grkit-methods/tests/nested.rs`) |
| one hole that moves | the boosted solution written out by hand, 1e-13 (there) |
| the equations of motion | derivatives of all ten components by dual numbers, 1e-15 (there) |
| orbits round one hole | the closed form in `grkit-prec`: the turn of a whole round from 8 to 20 GM/c² to 1.2e-4 rad (`crates/grkit-methods/tests/falling.rs`) |
| steps round two | Jacobi's constant $-p_t-\Omega p_\phi$ with the holes held apart, 2,000 GM/c³: 1e-10 for half of the bodies and 2e-7 for 90% (there); that it is constant is proved in [`Falling.lean`](../lean/GRKitChecks/Falling.lean) |
| where circles last | [Holman and Wiegert 1999](https://arxiv.org/abs/astro-ph/9809315), stars far from light's speed: round one of two out to $0.464-0.380\mu$ distances, and round both from $1.60+4.12\mu-5.09\mu^2$ on, μ being the other hole's share or the lighter one's. At μ = 0.2, 0.5 and 0.8 for the first and 0.2 and 0.5 for the second the change comes within a tenth of that (there) |
| the graphics card, in single precision | GRKit in double, three binaries up to 1,500 GM/c³, 4,096 bodies: the same fate for all but 1 in 100 at worst, and maps that differ by 1% of the gas, nearly all of it because the card blurs by a bell curve and GRKit by four boxes (`labs/tools/check_fall_gpu.mjs`) |

**Gas that pushes and rubs.** The lab's other choice, and only with a graphics card: the same start as a flat fluid with pressure and friction, `fluid.rs` in `grkit-methods` ([methods.md](methods.md) §14), `crates/grkit-web/src/fluid.rs` and `labs/parts/fluid-gpu.js`.
Two numbers are given and not worked out: how high the gas is beside its distance, h, and so how fast its sound is, $c=h\sqrt{\sum m/r}$; and Shakura and Sunyaev's α for the friction.

| Claim | Check |
|---|---|
| pressure | Riemann's shock tube in closed form: 0.6%, 0.3% and 0.15% of the gas misplaced with 64, 128 and 256 cells (`crates/grkit-methods/tests/fluid.rs`) |
| friction | the ring of [Lynden-Bell and Pringle 1974](https://ui.adsabs.harvard.edu/abs/1974MNRAS.168..603L): 3.6% off, while the ring changed by 40% (there) |
| gas round two masses | the torque of a ring of gas on a pair, after one round and from the eighth to the tenth: −0.0070 and −0.0047, where the eleven codes of [Duffell et al. 2024](https://arxiv.org/abs/2402.13039) have −0.0072 and −0.0046, each ± 0.0001 (there) |
| nothing is lost on the way, and nothing comes in | what leaves a cell enters the next one: proved in [`Fluid.lean`](../lean/GRKitChecks/Fluid.lean). Beyond the grid, which reaches to 7 distances at the start, there is no gas. What friction drives over that edge is counted, 0.2% by the end |
| the graphics card, in single precision | GRKit in double, cell by cell, two binaries up to 80 GM/c³: 1.6e-6 of the gas and of its momentum (`labs/tools/check_fluid_gpu.mjs`) |

Two thirds of the small discs are gone after 300 GM/c³, with 256, 384 and 512 cells each way alike (30.7%, 30.0% and 29.8% are left): there is little room between the last stable orbit and the tides, and spiral shocks rob that gas of its angular momentum.
A fluid has to go through every moment in turn, so the lab times the card first and takes as many cells as it can take on smoothly, 256 each way at least. On a slower card the clock goes more slowly and not by leaps. Without a graphics card GRKit does it itself on 108 cells each way, which takes some minutes for all of it. There 27.1% of that gas is left at 300 GM/c³.

**What it shows.** Round two equal holes a circle round one of them lasts out to about 0.27 d by Newton, and from 6 Gm/c² on by Einstein. So the room for a small disc closes at about d = 11 GM/c². In [Paschalidis et al. 2021](https://arxiv.org/abs/2102.06712), who have pressure and magnetic fields,
small discs without spin go at about 8.7. The gap reaches to about twice the distance, and because this gas has nothing that would move it inwards, the ring stays behind when the holes fall together.

**Method.** Each body steps by Runge and Kutta's rule of fourth order, by at most a tenth of a radian of a circle round the nearer hole. All meet every 4 GM/c³. The bodies need nothing of each other, so they come in batches: the lab starts with 16,384 on a graphics card, or 1,024 on
the processor, and adds more while there is time, up to a million or 65,536. Each is spread over the room that it had at the start. The states at up to 24 moments are kept to go back to.

**Limits.** Gas that only falls has no pressure, friction or heat, and so no shocks and no drift that feeds the holes. The fluid has no height and no heat of its own. Magnetic fields and the holes' spins are left out of both. Closer than about 8 GM/c² apart the space round both is an illustration, and what it is corrected by is faded out there. The picture is that of one moment everywhere, and not what would be seen. Distances are drawn so that
a circle round a lonely hole is 2πr long.

**There is probably no gas** round pairs of some tens of Suns ([Zhang et al. 2016](https://arxiv.org/abs/1604.02537) argue it for GW150914). Pairs of millions of Suns may have it.

### The view in 3D

What an eye near both holes sees of the fluid, by the gas's own light (`labs/parts/fluid-light.js` on a graphics card, and `crates/grkit-web/src/fluid.rs` on the processor). For each point of the picture a ray is followed back past both holes by the programs of [the lab where two holes merge](#two-black-holes-merge), and gathers the light of the gas on its way.

- **The light.** What friction heats the gas by goes out at once: $q=\nu(\sigma_{11}^2+\sigma_{12}^2)$ for a unit of mass. The gas lies about the plane in a layer as high as the fluid has it, $H=c/\omega$, and along a ray $dI/d\tau=S-I$ in the gas's own frame, with a source S for which each side of the layer is as bright as its heat however deep it is. The colour is a black body's of $T\propto q^{1/4}$. How hot and how deep the gas is, is set and not worked out, so the colours are chosen.
- **The shift.** $g=(-p_\mu u^\mu)^{-1}$ for a ray that the eye, at rest, receives with the frequency 1: Doppler's effect and the gravity of both holes in one. It makes the gas look g times as hot and $g^4$ times as bright.
- **The bending** is the ray's. **The delay:** a film of the gas is kept, 24 pictures of up to 768 points a side on axes that turn with the holes, and each ray meets the gas as it was when the light set out.
- **Each of the four can be taken away.** Without the bending the space is flat for light, so gravity does not shift it either.
- **How far out.** To one and a half times the ring's first outer edge, and over the last tenth of that the gas is shown less and less, so that it has no edge there.
- **What does it.** A graphics card by WebGPU, in single precision, many times a second. Or GRKit on the processor, in double precision: on 108 cells each way a coarse picture is there after a second, all of its light after some twenty, and the finest picture after some thirty (on one core of a server). The lab takes that where there is no such card.
- **The sky** is invented. It can have stars and clouds, stars alone, coloured squares that say from where light has come, or nothing, and lines 5 to 30 degrees apart or none.
- **Two spaces.** The gas moves in the nested fields above, and light goes through the two added up, because only those are known off the plane. Both put the holes in the same places to 0.02 GM/c² at the beginning.

| Claim | Check (`labs/tools/check_fluid_light.mjs`) |
|---|---|
| the shift | gas that is known, the merger lab's discs and ring, put into the film: against GRKit's rays in double precision. See below |
| the delay | straight light: 99% of the rays show the gas as it was when theirs set out, to 0.9 GM/c³ |
| the brightness | from above it is the heat to 0.3%, for layers from nearly clear to nearly black. The heat itself: card against GRKit, 1.1e-6 |
| the film | wound back and run again it is the same |
| all of it, in single precision | GRKit's own way through the same in double precision, from the gas's first step on, for three binaries: the light of half of the rays is the same to 0.18%, and of 99 in 100 to 0.29%. Most of that is probably the 16 bits of the card's film (inferred: rounding down would make just that difference, and it has that sign). Pictures with each of the skies: 99 in 100 shades within 1 of 255 |
| no steps in the shades | where friction has spread the gas it thins out evenly: no shade is more than 3 of 255 off its neighbours |
| the clock | while it plays it goes on evenly and never back, also where the card can't take the gas on as fast as the lab would like |

**How far the shifts are off**, as shares of g, over the 2,063 rays that meet gas away from an edge:

| | half of the rays | 90% | 99% | worst |
|---|---|---|---|---|
| 1 to 1, from 69° | 0.11% | 0.27% | 0.52% | 0.78% |
| 3 to 1, from 40° | 0.10% | 0.19% | 0.24% | 0.26% |
| 1 to 1, from 80° | 0.15% | 0.35% | 1.1% | 1.2% |

Each number is that of the discs or of the ring, whichever is further off. The reference gas is a sheet without height. Here light comes from a layer, mostly from its upper side, so the two meet the gas in slightly different places. In a layer half as high the errors are on the whole about half as large. Shorter steps of the rays and a finer film change next to nothing. So this is the layer's height showing and not a mistake of the rays.

Another 34 rays, one in sixty, graze an edge of some gas or run along the boundary between two images of it. The edge is sharp in the reference and a point of the film wide here, so such a ray can gather another piece of gas altogether. Nine in ten of them are within 2.4%, and the worst, from 80°, is off by 56%. Gas from the simulation has no such edges. Streams that are about as thin as a point of the film, some 0.1 GM/c² beside the holes, are blurred.

## Two clouds of gas collide

Two balls of gas, each held together by its own gravity, fall into each other (`labs/clouds.js`; asked by Tony, 2 Jan 2027). The method and its checks are in [methods.md, section 15](methods.md#15-approximate-clouds-of-gas-that-hold-themselves-together-cloudsrs-ballrs).

- **The clouds.** Each has its mass, its radius and so its density. Both are of the same kind of gas, $P\propto\rho^\Gamma$ without heat. They begin 1.3 times the sum of their radii apart, on the way that two points would have with the nearest approach and the speed that are set.
- **Weights.** In thousand Suns with radii about a million km, so that the masses read well. Only m/R counts: ten times as wide and as heavy is the same, ten times as slowly. Real gas as hot as this would be full of light, for which $\Gamma\approx4/3$ and far less can be carried: the lab says so.
- **What a slider does while it runs.** All gas of that cloud, wherever it is by then, gets $f$ times as dense and $f$ times as hot, and keeps its speed. The radius is what stays. A cloud by itself stays in balance ([`Clouds.weighed`](../lean/GRKitChecks/Clouds.lean)). Where the gases have mixed, each cell takes its share. The change is remembered with its time, so going back and on again makes it again. At the time 0 it makes a new pair instead.
- **How far the sliders go.** To nine tenths of what such a cloud can carry by Einstein. There Newton's gravity is off by a quarter. What comes past it is not in the lab yet.
- **What does it.** A graphics card by WebGPU, in single precision, on 64 to 192 cells each way. The card is timed first, and each picture gets the same small share of the gas's steps, sent along with it, so that slow cards go slowly and not by leaps. Or GRKit on the processor, in double precision on 32 cells each way, which is slow and coarse. States at up to eight times are kept to go back to.
- **The picture.** Straight rays through the gas, which gives out light as the square of its heat and holds some back. Colours, brightness and opacity are chosen, and the second power is as well: a black body's fourth would show the shock alone.

| Claim | Check |
|---|---|
| the gas and its gravity | [methods.md, section 15](methods.md#15-approximate-clouds-of-gas-that-hold-themselves-together-cloudsrs-ballrs) |
| the pair at the beginning | its weight and its energy in closed form, to 1% of what holds the clouds together on 32 cells each way (`labs/tests/numbers.test.mjs`) |
| a slider on the way | the gas of that cloud weighs that much more, all goes on as fast, and back at an earlier time all is as it was (there) |
| the graphics card | each cell and each point of its pictures against GRKit in double precision (`labs/tools/check_clouds_gpu.mjs`): pictures within 0.2 of 255 on the whole |

**Limits.** No light inside the gas, no magnetic fields, no clouds that turn to begin with, and Newton's gravity. The grid has an edge, and bound gas that swings out past it is lost: the lab shows how much.

## Draw a gravitational wave

The player draws a line. A hypothetical source follows it, its waves cross the Earth, and the lab shows what LIGO, Virgo, KAGRA and LISA would record, and how well the ground's detectors together can tell where it came from. A real
merger, GW170814, can take the drawing's place. The physics is `grkit-waves`, put together for the lab in `crates/grkit-web/src/waves.rs`. `labs/parts/earth-view.js` draws the Earth and the sky. `labs/tools/earth_film.mjs` makes a [film of GW170814](https://github.com/TonyXTYan/GRKit/blob/assets-only/films/earth-wave.mp4) with the same
pictures.

**The source is hypothetical, and the lab says so.** No known mechanism could move two masses like that. One mass alone cannot be moved about at all: what pushes it recoils, and the wave goes by the whole of what moves. So there are two equal masses, the second a mirror image
of the first, and the middle stays where it is. Whatever holds them would have to carry the force m v²/R over a length R. No matter can bear a stress above its own energy density, so it weighs at least about (v/c)² of the masses, 1% at a tenth of the speed of light. That is an estimate,
and the lab leaves the weight out.

**From the line to the wave.** With q(t) the smoothed line and m each mass, the quadrupole formula gives for someone straight above it

```math
h_+=\frac{2Gm}{c^4D}\frac{d^2(x^2-y^2)}{dt^2},\qquad h_\times=\frac{2Gm}{c^4D}\frac{d^2(2xy)}{dt^2}.
```

For a circle at speed v that is $8Gmv^2/(c^4D)$, twice a round. It is the leading order, good to about v/c. A line of straight pieces has corners, so it is averaged with a bell curve, for which place, speed, acceleration and jerk are all closed forms.
The top speed is held fixed while the length of the drawing in time changes: then its size grows with the time, h stays the same, and one line can be heard by LIGO or by LISA.

**What the Earth does.** In the coordinates of the usual textbook wave free masses stay where they are. What can be measured is the distance between them. From the middle of the Earth to a place x = r u it changes by

```math
\delta r=\frac12u_i u_j\int_0^r h_{ij}(t,su)\,ds.
```

If the wave is much longer than the Earth, that is ½ r uᵢuⱼhᵢⱼ: the whole planet turns into an ellipsoid at once, as it is usually shown. A wave of 200 Hz is 1500 km long, and the Earth is 12 742 km wide. Then stretch and squeeze follow
each other along the way and cancel, and only a belt across the wave still moves by the full amount. For GW170814 two waves lie over the Earth 50 ms before the peak, and three to six stronger than a tenth of the peak when it passes.

Rock is nearly made of free masses for that. A plane wave without divergence pushes on an elastic body only where its stiffness changes (Dyson 1969), so the ground lags behind free masses by a skin of about h v/ω, with v the speed of shear waves. At 100 Hz that is
two millionths of h r/2. For waves of minutes or hours it is not so, the Earth resists as a whole, and the picture is one of free masses only. The lab says so.

**What a detector reads.** The two arms' light is followed out and back through the wave, for arms of any length. LISA stands 20° behind the Earth, 2.5 million km to a side, its plane tilted by 60°. Noise is drawn at random from the published curves of the finished designs. A recording is shown
divided by its noise at each frequency, in the band where the signal is.

**Where it came from.** Two detectors that hear the wave a time τ apart leave a circle of directions, at the angle $\arccos(c\tau/d)$ from the line between them. Three leave two directions, mirror images in the plane of the three. The bands are two standard deviations wide, with σ = 1/(2πρσ_f)
for each detector (Fairhurst 2009). The bright patch is a sum over arrival time, direction, distance, tilt, phase and polarisation, as in BAYESTAR (Singer and Price 2016), with every direction and every place in space alike beforehand, out to where nothing could be heard. A match fainter than five times the noise, all detectors together, has no part in it, and where the best is below six the lab says that it cannot tell. It takes the shape of the signal as known exactly. LISA is left out, because it tells directions by its motion round the Sun.

| Claim | Check |
|---|---|
| where the detectors stand and how their arms lie | LALSuite, the detectors' own software: 5 cm and 1e-6 (`crates/grkit-waves/tests/instruments.rs`, `oracle/waves_reference.csv`) |
| antenna patterns, delays, sidereal time | LALSuite, 48 directions and times: 2e-6, 1e-9 s and 1e-4 rad |
| long arms | the transfer function in closed form (Cornish and Larson 2001) |
| noise curves | LALSimulation; LISA's against its published formula |
| distances, light along an arm | SymPy from the metric (`WAV-1`, `WAV-3` in `oracle/cas/`), and lengths added up in the metric itself (`tests/masses.rs`) |
| rock lags by v/ω | SymPy (`WAV-2`), and shear waves under a free surface by finite differences, 4% (`tests/masses.rs`) |
| the drawn source and its energy | SymPy (`WAV-4`), and sums for a circle written apart (`labs/tests/numbers.test.mjs`): strain 0.2%, energy 5% |
| loudness | LIGO's noise formula and the surveys, by hand: 4% (there) |
| two directions from three detectors | SymPy (`WAV-5`) |
| the patches hold what they say | 800 made-up sources in noise: of the areas for 90%, 87% held the source, and of those for 50%, 48% (`tests/locate.rs`) |
| GW170814 | the delays 8 and 14 ms from the published place, within 0.5 ms. The noise is scaled so that the signal-to-noise ratios are the published ones |
| the picture | its edge against the numbers behind it, 2% of the radius (`crates/grkit-web/tests/waves.rs`) |

**GW170814 is found better here than it was.** The patch for 90% is about 25 square degrees with three detectors, and some 330 with the two of LIGO. The search on the day's data gave 1160 with two and 100 with three in its first minutes, and 60 with three in the end. This lab knows the masses, spins and calibration beforehand, and the real search did not. It also has the finished
detectors' noise curves, raised as a whole, and not those of that day.

**What is drawn larger than it is.** The ground of GW170814 moved by 4 × 10⁻¹⁵ m at most, and is drawn some 10²⁰ times larger. The arms' stretch is drawn larger still, and the arms themselves are drawn hundreds of kilometres long. The panel gives the factor. The colours in space
show h₊ and are no light.

**Limits.** Waves to first order only. The Earth is a sphere for the ground and the ellipsoid WGS 84 for the detectors. The orbit's tilt of GW170814 is assumed, 150°. Nothing was tried with a real seismograph in mind: this is no forecast of what one would show. Coastlines: Natural Earth, public domain, thinned by `tools/coastlines.py`.

## Black hole energy generator

A game. A power station stands on a ring round a spinning hole. The player throws capsules in and splits them on the way down. `crates/grkit-web/src/generator.rs` has the physics, `labs/parts/station.js` the
rules, `labs/parts/station-view.js` the pictures.

**How to play.** Drag to aim, let go to throw, press again to split. In the blue circle, the ergosphere, more comes back than was thrown, and the deeper the better. A throw to the right of the *brink* comes back by
itself. One to the left of it falls in unless it is split, and it gets deeper, so the best throws are those that are lost if nobody acts. The ring round the number closes at the last chance. A lamp stands for a
thousandth of the hole's first mass. The game ends when the hole is spent or has swallowed three convoys. Spent is a rule of the game and no law of nature: the
best split would bring back 103% or less. The hole then still has about 85% of the most spin, and some 12% of its mass could be had by ways that waste less.

**Why it pays.** This is Penrose's process with light. The capsule has energy 1 (its mc², thrown as if from rest far away). It turns wholly into two flashes, back to back and equal in its own frame. With u its
velocity and n a unit vector across it, they are $k_1=(u+n)/2$ and $k_2=(u-n)/2$. Far away a flash is worth −k·∂ₜ, if it gets there. The part of ∂ₜ across u has the length $\sqrt{1+g_{tt}}=\sqrt{2/r}$ on the equator, whatever the spin and
whichever way the capsule moves. So with n straight against it

```math
E_1=\frac12(1+\sqrt{2/r}),\qquad E_2=\frac12(1-\sqrt{2/r}).
```

At r = 2, the edge of the ergosphere, E₁ is all that was thrown. Further in, E₂ < 0 falls into the hole, which then has less mass. At r = 1, the horizon of a hole that spins as fast as can be, E₁ is (1 + √2)/2 = 120.7%.

**Why not always the deepest.** A flash that starts inwards comes back only if it has a turning point ahead, outside the horizon. With b = L₁ − aE₁ that is a root of E₁²r³ + (a²E₁² − L₁²)r + 2b². For a hole at 99.8% of
the most spin the best is 118.0%, at 90% it is 105.5%, and below 76.7% nothing is gained at all. That is the best of this one way of splitting. Two rounder numbers
overstate it: E₁ at the light's own circular orbit would be 106.7% at 90%, and 1/√2 = 71% is the spin at which that orbit comes into the ergosphere. The flash sent back here starts inwards, and it turns only from
further out than that. Outside the ergosphere the weaker flash can get away where the better one does not, and then the game counts what really comes back and what really fell.

**The limit.** What falls in has E ≥ Ω L, with Ω = a/2r₊ the rate of the horizon. So M_irr = M√((1 + √(1 − a²))/2) never falls, and at most 1 − 1/√2 = 29.3% of a hole's mass can come out. The hole of the game starts at 99.8%, with
27.1% to give. Shallow splits take the spin and bring little: most of what is lost to the player is not eaten but wasted, as growth of M_irr. The chart shows it.

**What a good run is.** Played without a fault, always just under the brink and split at the last moment, a game gives 79 lamps in 16 throws. A program that plays like a careful person gets 35 to 55. A convoy that falls in whole is not all lost:
it brings turn with it, and a tired hole spins faster for it. Used on purpose, that is the only way to a hundred lamps.

**What is made up.** The rules and the pace. A second is 30 GM/c³ far out and 9 deep in, and the light is hurried along where it goes round many times. Everything else that moves goes by a clock far away. That is why nothing is ever
seen to cross the horizon: what is swallowed is shown for a while as a red mark that goes round with it. The dust shows how fast space is dragged, −g_tφ/g_φφ.

| Claim | Check |
|---|---|
| energies and momenta of both flashes, for any spin, place and aim | derived in SymPy and compared at 40 digits, `GEN-1` in `oracle/cas/`, 1e-12; no other direction brings more, tried over the sphere (`tests/generator.rs`) |
| who gets away | the cubic's roots at 40 digits (`GEN-2`), and the paths themselves followed out or in (`tests/generator.rs`) |
| the brink 2(1 + √(1 − a)), the best that each hole can give | SymPy, and the discriminant of the cubic (`GEN-3`), 1e-7; the paths on either side |
| the horizon never shrinks | the first law in SymPy (`GEN-4`); 1.4 million throws of 1, 5 and 8% of the hole, all with growth (`tests/generator.rs`) |
| a whole game | mass, spin and M_irr after each throw, played once more at 40 digits (`GEN-4`), 1e-12 |
| the ways that are drawn | angle and time against quadratures (`labs/tests/numbers.test.mjs`) |

**Limits.** Matter that turns into two clean flashes, sent the best way, is better than any engineering. A convoy weighs 5% of the hole, but its capsules are followed as test bodies, each like the first, and the hole changes only when all are in. Nothing is radiated in
gravitational waves. A fed hole is held at 99.8% of the most spin, about where a real disc would hold it (Thorne 1974): test-body numbers would carry it past 100%, which nothing can. Lamps light up near where the light comes in, whoever they belong to.

## Stellar collision

Two stars of gas collide, and beside them stand a compact remnant, a tracer toy and a binary merger. It came to GRKit from a repository of its own, and has a page, controls and code of its own: [`labs/stellar/`](../labs/stellar/README.md).

**Which gravity.** The gas follows Newton's. So do the tracers of the toy. General relativity comes in with two parts: the remnant, one hole at rest with test bodies round it (exact), and the merger's page, which plays rays through an approximate metric of two holes fitted to SXS:BBH:0305 and then through Kerr's. The three do not follow from one another: the gas doesn't turn into the hole.

**The gas** is not worked out in the browser. Three encounters were computed beforehand by smoothed-particle hydrodynamics with self-gravity and shocks, and the lab plays them back. It draws 16 384 of up to 80 000 particles, moves them between saved moments by cubic curves through places and speeds, and adds each one's kernel up along the line of sight. **Light takes time to arrive** draws every particle where it was when its light set off, $`t_e-\hat n\cdot x(t_e)/c=T`$. For real stars c is 686 times $\sqrt{GM/R}$ and nothing would show, so the slider goes down to a c just above the fastest gas.

| Claim | Check |
|---|---|
| the solver | Sod's shock tube, Sedov's blast wave and a star that stays in balance, against their exact solutions |
| the encounters | energy kept to 1.4 parts in 10 000 or better (`labs/stellar/tests/check_replays.py`); the head-on one repeated with 4 000 and 10 000 particles a star |
| when light left the gas | the closed form for straight paths; SRKit's `Worldline.send` for curved ones, 5e-5 of the unit of time |
| rays round the remnant | SciPy's quadrature, 33 rays; GRKit's closed form, 265 rays, impact parameter within 1e-4 GM/c² (`labs/stellar/gr/grkit.test.mjs`) |
| their shift in frequency | `grkit-render`'s `g_stationary`, 1e-13 |
| the photosphere | $4\pi R^2\sigma T^4$ of an even ball, 4% off |

**Limits.** No nuclear burning, no cooling, no magnetic field. The mass that is thrown off is good to a factor of about 1.5. The photosphere and the light curve are estimates from the outermost gas that the particles resolve, not radiative transfer. Late in each encounter a single puff of thin gas hides the whole picture, so they say nothing about the merged star then. [More on the method and its limits](../labs/stellar/hydro/README.md).

**Credits.** The merger's page rests on [SXS:BBH:0305](https://doi.org/10.5281/zenodo.13182440) by the SXS Collaboration, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), modified: the run's masses, spins and horizon tracks were resampled and used to compute the ray maps. Its Milky Way panorama is by Axel Mellinger, University of Potsdam, via Stellarium. The rendering engine is loaded from the flight scene on the same host and checked by its hash.

## Without a network

A lab that you opened once on the site works again without a network, on a train or in a lecture hall. A button at the bottom of the front page keeps all of them on your device, in about 4 MB, but for the stellar collision, whose saved runs are 38 MB. With a network you always get the labs as they are now.

The pictures, clips and scripts that your browser has fetched stay on your device too, up to 64 MB for this site, so a later visit downloads only what has changed. That holds for the runs of the stellar collision as well.

## In your own page

Each lab but the stellar collision has a page without the site's header, made for a frame:

```html
<iframe src="https://tonyxtyan.github.io/GRKit/embed/orbits/?spin=0.9&distance=6&speed=0.4&caption=on" title="Black hole orbits"
  style="width: 100%; aspect-ratio: 16 / 10; border: 0" loading="lazy" allow="fullscreen"></iframe>
```

`orbits` can be `lens`, `trip`, `merger`, `message` or `generator`. What follows the `?` sets the lab up. A name or value that the lab does not know is left out, and the browser's console says so.
A setting that the address leaves out is as the lab starts. The trip opened at twice light over 16 light-seconds until January 2027, and links from before then left that out. So in a link, a frame or a slide that doesn't say `v`, `length` or `flow`, they are 2, 16 and alcubierre still (`unsaid` in `labs/trip.js`). Links that the lab makes now always say all three.
A frame is drawn on automatic, which begins on medium and follows how fast the pictures come. The trip and the merging holes stay on medium. The graphics level that a reader chose on the site is not used there, and there is no word for it in the address.
The circle under the picture opens what a reader can switch: light or dark, more contrast, animation, and units where the lab has them. Each starts as the address says, and a choice lasts for the visit. `switches=off` leaves the circle out, and `theme=device` goes by what the reader's device asks for.
With `units=si` orbits and the lens show their numbers in kilometres, seconds and km/s, and the trip in metres, seconds and km/s. What is drawn into a picture, such as the ends of the orbits' chart, stays in the lab's own units. For the first two `scale` says what the hole weighs: `ten` (Suns), `sgr` (4.3 million) or `m87` (6.5 billion). Settings in the address stay in the lab's own units.

| lab | settings |
|---|---|
| `orbits` | `speed` 0 to 0.95 (of light), `heading` −180 to 180 (degrees from straight out, 90 with the spin), `distance` 2.2 to 60, `spin` 0 to 0.98, `clock` own or far, `newton` on or off, `place` (degrees) |
| `lens` | `distance` 8 to 120, `light` bent or straight, `gas` none, thick or disc, `from` 6 to 16 and `wide` 8 to 40 (the disc's edges, GM/c², at least 2 apart), `high` 5 to 35 (the scale height of the thick one, % of the radius), `hot` 1000 to 40000 (K), `bright` 0.1 to 10, `depth` 0.1 to 10 (optical, of the thick one), `clumpy` 0 to 200 (%), `shift` on or off, `tilt` 0 to 180 (the inclination, degrees from face on) and `roll` −180 to 180 (degrees that it is turned to the left), `sky` stars or grid, `drift` on or off, `x` and `y` −34 to 34 (degrees, with `drift=off`), `marks` on or off |
| `trip` | `v` 0.5 to 4, `length` 10 to 30, `show` all, origin, destination, aboard or chart, `side` none, now, seen or both (the strip on top), `fov` 25 to 150 (degrees, in the four windows), `doppler` hue, seen, map or off, `grid` on (a line every 15°), fine (every 5°) or off, `rings` on or off, `frame` ends or ship and `floor` space or radar (the chart), `pings` ship, ends, both or none, `detail` auto (the graphics card), or GRKit's own pixels: coarse, usual, fine or finest, `flow` alcubierre or natario |
| `merger` | `heavy` 5 to 150 and `light` 2.5 to 150 (Suns, `light` from a tenth of `heavy` up to it), `spin` and `other` −0.85 to 0.85, `distance` 40 to 8000 (millions of parsecs), `gas` none, thick or discs, `lean` 0 to 180 (the inclination of the gas to the orbit, degrees), `where` all, small (the discs round each hole) or ring, `room` 30 to 100 (% of the tides' room that the small discs fill), `ring` 1.3 to 3 (where the ring ends, over where it begins), and `high`, `hot`, `bright`, `depth`, `clumpy` and `shift` as for the lens, `near` 20 to 120 (how far the eye is, GM/c²), `wide` 8 to 100 (how wide its view is, degrees), `tilt` 0 to 180 and `turn` −180 to 180 (degrees), `ride` hover or round, `play` eased, even or real, `rounds` 4 to 20, `pitch` raised or true, `check` on or off, `steps` long, usual or short, `detail` as for the trip, or `webgl` for the graphics card without WebGPU. Its `time` is in milliseconds on the Earth from the beginning |
| `message` | `source` spiral, round, shake, sos or GW170814, `lasts` 0.05 to 100000 (seconds), `fastest` 0.01 to 0.3 (of light), `suns` 0.1 to 1000000, `distance` 1000 to 1e10 (light-years), `detectors` any of H, L, V, K and I (LISA) joined by `+`, `noise` on or off, `sample` 1 to 99 (which noise), `ground` ripples, usual or still, `longitude` and `latitude` (of the source), `smooth` 0.003 to 0.05, `yaw` and `pitch` (of the view). Its `time` goes from 0 to 1 |
| `generator` | `help` full, light or none, `pace` calm, usual or quick |
| every lab | `time`, `play=off`, `theme` dark or light, `picture` stage or chart; and `on` or `off` for `buttons`, `caption`, `controls`, `advanced`, `link` |

### On a TeXCast slide

[TeXCast](https://github.com/TonyXTYan/TeXCast) turns LaTeX into slides, as a PDF and as a page that is alive in a browser. Every lab but the stellar collision is a component for it, called `grkit-` and its name. Save
[`grkit-labs.js`](https://tonyxtyan.github.io/GRKit/lab/grkit-labs.js) beside your deck. It has those labs and GRKit itself, and asks for nothing else, so the deck works without a network:

```latex
\Component[in=figure,align=center,script=grkit-labs.js,width=88,height=56,
  params={spin=0.9,distance=6,speed=0.4,time=0},
  at={2}{time=200,duration=5}]{grkit-orbits}
```

`params` has the settings to start from, and `at={2}{…}` what is different from step 2 on. `time` makes the lab stand at a time. Without one it plays by itself, and the PDF shows a typical moment.
**Advanced** on a lab's page has a button that copies these lines as the lab stands there. [QMKit's guide](https://github.com/TonyXTYan/QMKit/blob/main/docs/demos.md#on-a-texcast-slide) has the settings that every slide takes, and a whole deck to start from.

In a PDF nothing is drawn on a graphics card. A picture of the lens or the trip takes some seconds there, and the two merging holes are coarse.

## See it on your own computer

Needs Rust, Python 3 and Node 22, and nothing from npm.

```sh
git clone --recurse-submodules https://github.com/TonyXTYan/GRKit && cd GRKit
labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site
```

Then open `http://localhost:8000`. The checks:

```sh
cargo test --release -p grkit-web -p grkit-exotic -p grkit-methods -p grkit-waves
labs/tools/build_wasm.sh && node --test labs/tests/numbers.test.mjs labs/tests/site.test.mjs
node labs/tools/from_qmkit.mjs --sums        # QMKit's files are as they were taken
node labs/tools/check_shader.mjs             # the lens's two tables above; needs moderngl and numpy
node labs/tools/check_trip_shader.mjs        # the trip's
node labs/tools/check_merger_shader.mjs      # the merger's, for WebGL 2
WEBGPU_AT=DIR node labs/tools/check_merger_gpu.mjs     # and for WebGPU; needs the npm package webgpu in DIR and a driver for Vulkan
node labs/tests/browser.mjs SITE SHOTS       # real browsers; needs Playwright, which CI installs
                                             # the stellar collision has its own checks: labs/stellar/README.md
```

## To write another

1. A lab is one file in `labs/`, called by its name. It says its settings, its simulation, its pictures and its words with `define` (`labs/kit/define.js`), and gets every number from `labs/kit/gr.js`. `labs/orbits.js` is the pattern. Add it to `labs/all.js`.
2. What it needs of GRKit goes into `crates/grkit-web`, first as a Rust module with tests and then as a function in `lib.rs`.
3. Give it a heading here, and name that heading in `GUIDE` in `labs/tools/pages.mjs`.
4. Its title, area, level, tags and related labs go under `labs` in [`kit.json`](../kit.json). The front page is made from that, and so is the [page of all kits](https://tonyxtyan.github.io/PhysicsKits/), which takes it and the picture from `main` once a night, or at once with **Run workflow** under Actions, Pages, in [PhysicsKits](https://github.com/TonyXTYan/PhysicsKits).
5. Its moving picture for the front page comes from `labs/tools/thumbs.mjs`, which writes to `labs/thumbs/`. Git ignores that folder. Made smaller, the two files go to `media/labs/` on the branch `assets-only` ([site/README.md](../site/README.md)). Until then the card shows a still.

   ```sh
   ffmpeg -i labs/thumbs/NAME.mp4 -vf scale=720:450:flags=lanczos,fps=30 -c:v libx264 -preset veryslow -crf 27 -pix_fmt yuv420p -movflags +faststart -an media/labs/NAME.mp4
   ```
