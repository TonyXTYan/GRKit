# What a white hole and a warp bubble look like

Date: 25 Dec 2026; the trip, 26 Dec. Crate: `grkit-exotic`, on the metrics of `grkit-bridges` ([bridges.md](bridges.md)) and `grkit-warp` ([warp.md](warp.md)). G = c = 1.

**In short.** A metric fixes how light travels. It does not fix what shines. For most scenes that is a detail; here it is the picture.

- **White hole**: outside its disc it looks exactly like a black hole. Inside the disc one sees whatever one assumes comes out of the past horizon.
- **Warp bubble, from inside**: the sky ahead is raised by 1 + v, the sky astern lowered; faster than light, a cap of the sky never arrives.
- **Warp bubble, from outside, faster than light**: nothing, then the ship is there at once, and goes ahead. It has no image running backwards, though a
  source faster than light in flat space would.
- **A trip faster than light**: the origin sees the ship leave at 2/3 of the speed of light. The destination sees it arrive before it sees it go. The traveller sees the clock ahead run three times as fast, and nothing behind.

**How the models stand.** The white hole is an *exact solution, idealised*: no collapse makes one. The bubble's metric is *prescribed*: the matter
it would need has negative energy, and nothing says such matter exists. The skies, the ink and the temperatures are invented.

## 1. The white hole

![Four white holes](exotic-views/white-hole-four-answers.jpg)

Eye at rest at r = 15 M. Follow a ray back from it, with impact parameter b. The path is

```math
\begin{gathered}w^2+b^2u^2A=1,\qquad \frac{d\phi}{d\sigma}=b,\qquad \frac{dw}{d\sigma}=-b^2(u-3u^2+2Q^2u^3),\\ u=\frac1r,\qquad w=\frac{du}{d\sigma},\qquad A=1-2u+Q^2u^2\quad(M=1).\end{gathered}
```

- **b > 3√3 M** turns round outside and ends on the sky. That uses the outside only, which a white hole shares with a black one. So the lensed sky is the same
  (checked against `grkit-render`'s Kerr camera at a = 0).
- **b < 3√3 M** goes in. Outside a star that collapsed it would hug the star's surface for ever. Here, in the maximal extension, it crosses the *past*
  horizon at a finite affine parameter and ends on the past singularity. That is a beginning. No equation says what is on it.

So the disc needs an assumption, and each panel makes one:

| assumed | g in the middle | g at the edge |
|---|---|---|
| nothing shines | | |
| dust of energy 1 streams out and shines where it crosses r = 2 M | 2.148 | 0.277 |
| the same dust shines at r = 0.2 M | 4.471 | 0.039 |
| charge Q = 0.8 M: the ray turns inside r₋, and leaves for the sky of the universe before | 1.074 | 1.074 |

`g` is the frequency at the eye over that at the source. For the dust, with s = √(2M/r) its speed of rise,

```math
\frac\omega E=\frac{1+s^2b^2/r^2}{1+sw},
```

which is finite on the horizon. **Why a white hole is not red.** At a black hole's horizon outgoing light is lowered without bound because the source falls away from us and
hangs there. Here the source comes *towards* us, and the two effects leave ω = E/2: light from the middle is *raised*, by 2/√A(eye). **Why the deep one shrinks to a point.** Near r = 0 the
sphere is small, so light with any b > 0 needs a transverse momentum b/r there. It pays for that on the way out: g → r/b. Only light straight out is raised, as √(2M/r).

The charged panel needs no data at a singularity. It needs an inner horizon that lets things through instead, and [bridges.md](bridges.md) §3 says why a real one would not.

**A ball that bursts out** (`white-hole-outburst.mp4`, not in the repository; the command is below). A ball of dust leaves the singularity, comes out of the white hole, rises to 10 M and falls back into a
black hole: Oppenheimer and Snyder's collapse together with its own time reverse, an exact solution. The eye is at 30 M, and the clock starts when it sees the ball at its largest.

| clock / M | −30.1 | −30 | −27 | −20 | 0 | 20 | 40 | 50 | 60 |
|---|---|---|---|---|---|---|---|---|---|
| g in the middle | 2.88 | 2.36 | 1.43 | 1.18 | 0.926 | 0.735 | 0.458 | 0.227 | 0.041 |

The first light comes at −30.151 M, a blue point that opens into a disc. The end is an ordinary collapse. The ball keeps one temperature, which is a drawing choice: real dust would start hot and cool.

## 2. The bubble from inside

![Ahead and astern at three speeds](exotic-views/warp-passenger.jpg)

Alcubierre's flow with a wall from r = 1 to 1.5: f = q⁴(35 − 84q + 70q² − 20q³), exactly flat inside and outside. Constant speed: an eternal bubble, neither made nor stopped, so the three columns
are three bubbles and not a journey.

In the bubble's chart E = |p|(1 + w·n) is conserved, with w = 0 at the centre and −v x̂ far away. Hence g = 1 − v n_x = 1 + v cos α, α the angle of the source from the direction of flight, whatever the
wall does. For v > 1, light with n_x ≥ 1/v is never caught up: the part (1 − 1/v)/2 of the sky, a cap around the point astern, does not arrive. At v = 2 that is a quarter. The
whole rear view is filled by the rest, stretched, and lowered to nothing in the middle. Followed back, a ray astern is slow to leave the wall; the one exactly astern never does.

## 3. The bubble from outside

![Two flows, faster than light](exotic-views/warp-two-flows.jpg)

The eye rests 4 from the path (bubble radius 1), looking across it. v = 2, from left to right; t is the time since the closest approach.

**No image runs backwards.** In flat space a source faster than light is seen twice after it has passed: the time at which light sent at s arrives, T(s), has a minimum, since
dT/ds = 1 − v n_x changes sign. The branch with n_x > 1/v runs backwards. But light from the *ship* starts with E = ω₀ > 0, and outside E = ω(1 − v n_x). So n_x < 1/v always, and that
branch is missing. Of the 2 000 to 8 000 rays a frame (320 × 180) that meet the bubble with E < 0, none ends on the ship, in either flow. The dark shape that runs off to the left is
where that image would be: the wall alone, bending the sky.

**It appears with the Mach cone.** The first light comes at t = 2.11, when the cone of [warp.md](warp.md) §4 reaches the eye (to 1e-3, tested). It lingered at the horizon ahead, so it is
raised without bound: at most g = 11.5 at t = 2.13, 2.6 at 2.3, 1.0 at 3, and towards 1/(1 + v) = 1/3 in the end.

**Black** in Alcubierre's flow is sky with g as good as zero, light that lingered at a horizon.

**Natário's flow** (below) can show the ship twice for a while: the wall brings its light to the eye by two ways. Both have E > 0.

![Slower than light](exotic-views/warp-slow.jpg)

**A horizon below the speed of light.** To have no expansion, Natário's flow must stream back in the wall, at up to v|f + ½rf′ − 1|. For this wall that is 3.31 v, so faster than light from v = 0.302
on. At v = 0.5 some rays, followed back, stay in the wall for good: their frequency has grown by 1e100 and they have not left. That is a past horizon, as in a white hole, and
what shines there is again free, so it is drawn black. A thicker wall helps slowly:

| wall from 1 to | 1.5 | 2 | 3 | 4 |
|---|---|---|---|---|
| fastest stream / v | 3.31 | 2.27 | 1.78 | 1.62 |
| faster than light from v = | 0.302 | 0.441 | 0.563 | 0.617 |

That such rays exist at v = 0.5 is computed, by three engines. That light can be caught whenever the stream passes 1, and only then, is inferred.

## 4. One trip, from both ends and from aboard

![One trip seen from the origin, the destination and the ship](exotic-views/warp-trip.jpg)

The bubbles above are eternal. A trip needs a speed that starts and ends at rest, `v(t)`, with the same flow round the moving centre x_s(t). At v = 0 there is no flow, so before the start and after the stop space is
flat and there is no bubble. Whatever v(t) is, $X=x-x_s(t)$ turns the inside into $-dt^2+|dX|^2$: the ship is in free fall throughout and its clock agrees with those at both ends. Here v rises to 2 in 2, falls again in 2, and the distance is 16, so
the trip takes 10 and light takes 16. Both eyes stand 5 beyond the ends and 2.5 to the side. The balls beside the path turn once in 12, so that their clocks can be read.

**From the origin** the ship is seen to go at v/(1 + v) = 2/3, slower than light, its clock running at 1/(1 + v) = 1/3. Light sent backwards is never held up. On the axis the ship's clock reads 1 at t = 7.2, 5 at 19.2 and 10 (the stop) at 30.6:
the origin watches for 30 what took 10.

**From the destination** nothing is seen of the trip, until it is over. Light sent ahead in the cruise is held in the front wall, at f = 1 − 1/v, and let go when the bubble slows down.

- *On the axis*, two rays cannot pass each other, so everything is seen in its order: the last five units of waiting and the ship's clock from 0 to 8 go by within 0.021, raised by up to about 5e13. Then comes the ship, at rest. This is the
  burst that McMonigal, Lewis and O'Byrne (2012) found for what a bubble collects.
- *Beside it*, that light goes past. The ship is there at t = 13.6, while it is still seen waiting at the origin. For a while the destination sees it at both ends. No image runs backwards between them; a dark ball does. There the bubble ran over the light on
  its way, and what gets through is as good as black.

**From aboard**, the sky ahead and the destination's clock run at 1 + v, up to 3 times as fast. Astern, for v > 1, the origin's clock is seen to slow down and stop, near its reading at the start, and its g falls towards 0. After the stop the
traveller, too, sees the dark ball run home. Behind it the origin comes out as it was 16 ago, before the ship had left.

**What the traveller cannot do** is stop. For v > 1 no signal from the ship reaches the front of its wall, so v(t) has to be laid down beforehand, by somebody else. The metric is prescribed; where the matter comes from, and what holds it, is not answered.

**Two engines**: ray optics with the speed of the moment, and Hamilton's equations for the time-dependent metric in four dimensions, where p_t is no longer conserved but integrated. Over both flows, v = 0.8 and 2, three eyes and eight moments, they
agree on what every ray meets but for at most one at a rim in 1000, and to 1e-7 (Alcubierre) or 1e-5 (Natário) in direction, shift and time of departure. On the axis the rate at which a clock is seen to run equals g, as it must.

## 5. The engines

| engine | what it solves | white hole | bubble |
|---|---|---|---|
| closed form | one or two Carlson integrals a ray, without finding the quartic's roots | yes | |
| steps | the planar path; or ray optics in a moving medium. Fourth order, fixed steps, eight lanes, `f64` | `binet` | `optics` |
| four dimensions | Hamilton's equations for the metric itself, derivatives by forward-mode duals, DOP853 | time-reversed Kerr–Schild | `grkit-warp`'s |
| table | one angle against another | the ball | passenger |
| reference | extrapolation in wide floats | 256 bits | 128 bits |
| GPU | the steps again, in WGSL `f32` (`grkit-render-gpu`) | yes | yes |

They share the scene and the viewing directions, and little else: the hand-written gradients of `optics` meet the metric only in the comparison.

**How far they differ**, as the angle between the points where a ray ends, in radians (a pixel of a 1280-wide picture is about 1.3e-3). In no scene did two engines disagree about *what* a ray meets.

| against the best | median | 99 % | worst | conserved |
|---|---|---|---|---|
| closed form against 256 bits | 6e-16 | | 5e-14 | |
| four dimensions (1e-12 a step) against the closed form | 1e-13 | 5e-12 | 1e-10 | null norm 2e-12, spin 6e-13 |
| the same, Q = 0.8 | 6e-14 | 2e-10 | 1e-8 | 4e-13, 7e-13 |
| four dimensions against 128 bits, bubble at v = 2 | 3e-12 | | 7e-10 | null norm 2e-8 of ω² |
| GPU kernel, dust at 2 M | 4e-7 | 1e-5 | 2e-3 | |
| GPU kernel, Q = 0.8 | 5e-7 | 2e-3 | 0.4 | |
| GPU kernel, passenger at v = 2 | 2e-7 | 8e-7 | 1e-6 | |
| GPU kernel, outside at v = 2, Alcubierre / Natário | 2e-8 | 2e-6 / 3e-5 | 2e-5 / 3e-2 | |

The bubble's null norm is worse than its angles because each of the wall's ends has a joint in the fourth derivative of f, which an adaptive step crosses.

The GPU column is `f32` on llvmpipe, Mesa's software adapter: it tests the kernel, not a GPU. A real one probably does worse (inferred, as in `grkit-render-gpu`'s README). Its worst rays are where a small change
of b sweeps the sky: at the edge of the disc, and in the middle of the charged one. At 480 × 270, 0 to 3 pixels a picture are off by 8 levels or more, and 430 in the charged one.

## 6. Timings

On four threads of a cloud Xeon at 2.1 GHz, microseconds a ray, best of three. **Rough: a shared machine, and nothing here was tuned.** `n` is steps to a radian, or to the wall.

| scene | engine | µs | median error | 99 % |
|---|---|---|---|---|
| white hole | closed form | 0.14 | (reference) | |
| | steps, n = 6 | 0.11 | 2e-6 | 8e-6 |
| | steps, n = 24 | 0.30 | 9e-9 | 2e-8 |
| | steps, n = 96 | 0.98 | 4e-11 | 6e-11 |
| | four dimensions, 1e-6 | 17 | 6e-8 | 5e-6 |
| | four dimensions, 1e-12 | 55 | 1e-13 | 6e-12 |
| passenger, v = 2 | table of 4096 | 0.015 | 2e-9 | 5e-9 |
| | steps, n = 12 | 0.52 | 6e-7 | 1e-6 |
| | steps, n = 48 | 2.1 | 2e-9 | 5e-9 |
| | four dimensions, 1e-9 | 15 | 2e-9 | 1e-8 |
| outside, v = 2 | steps, n = 24 | 5.0 | 2e-8 | 1e-6 |
| | steps, n = 96 | 21 | 9e-11 | 4e-9 |
| | four dimensions, 1e-9 | 17 | 3e-9 | 2e-7 |
| | four dimensions, 1e-12 | 30 | 2e-12 | 1e-9 |

At equal accuracy: for the white hole nothing beats the closed form, which costs what the coarsest steps cost and is exact. For the passenger the table wins once it exists. Outside, fixed steps are for
pictures, and below about 1e-8 the adaptive order-8 rule on the bare metric overtakes them, although it knows nothing of the problem. The four-dimensional rows hold the price of generality: tens of times the path equation.

**On a real GPU**, not measured:

```sh
cd crates/grkit-render-gpu && cargo run --release --bin exotic-gpu -- 1920 1080
```

It prints the adapter, the time of each scene, and its differences from the `f64` engines.

## 7. What is checked, and how

| Claim | Check |
|---|---|
| the path through the horizons, the photon sphere, the start in Kerr–Schild | SymPy (`EXO-1`) |
| the sweep without roots | SymPy, an identity in all five coefficients (`EXO-2`); the compiled code against mpmath quadrature, 36 rays, 1e-13 |
| the dust's shift, its limits, the ball's u(η) | SymPy (`EXO-3`); compiled shifts at 1e-9 or better |
| the bubble's ray equations for any flow, both hand-written gradients, who sees what | SymPy (`EXO-4`; Natário's gradient at points with exact numbers); passengers' rays by an extrapolated midpoint rule in 30 digits |
| the engines | against each other and the references (`tests/`) |
| the outside is a black hole's | the Kerr camera at a = 0, 500 rays, 1e-10 |
| the outburst | geodesics in the reversed Kerr–Schild chart that watch the surface by its own clock, 280 rays: places to 1e-7, shifts to 1e-6 |
| no image backwards; it appears with the cone | rays, both flows; `grkit-warp`'s cone |
| the trip: flat inside for any v(t), the ray equations, the law of the speed | SymPy (`EXO-5`); arrivals and shifts on the axis against a separate one-dimensional integration, 1e-7 |
| the trip's cruise | a long one against the eternal bubble's engine, 1e-7 |

`cargo test --release -p grkit-exotic`; `python3 oracle/cas/run.py EXO`. `oracle/cas/wolfram/exotic.wl` repeats three of the five by other routes; it is optional and nothing rests on it. Nothing here is proved in Lean, and nothing is certified: these are pictures.

**Inferred, not tested.** That light can be caught in Natário's wall exactly when its stream passes 1. How a real GPU's `f32` compares.

**Limits.** Test light on fixed metrics. Uncharged or charged, without spin: a rotating white hole has the same outside as a Kerr black hole, but its inside is not traced. The ball's surface is opaque and has one
temperature. The sky is at infinity and at rest. Rays that sweep more than 60 radians are drawn black.

## 8. Reproduce

```sh
cargo build --release -p grkit-exotic
python3 tools/exotic/media.py OUT              # every picture and clip, captions burnt in; needs Pillow and ffmpeg
cargo run --release -p grkit-exotic --example view_numbers
cargo run --release -p grkit-exotic --example view_bench
target/release/grkit-exotic hole out.ppm --inside=0.5 --r=8 --fov=90       # or your own
```

## References

M. Alcubierre, *Class. Quantum Grav.* 11, L73 (1994). B. C. Carlson, *J. Comput. Appl. Math.* 174, 355 (2005), on elliptic integrals. J. Natário, *Class. Quantum Grav.* 19, 1157 (2002). J. R. Oppenheimer & H. Snyder, *Phys. Rev.* 56, 455 (1939). C. Clark, W. A. Hiscock &
S. L. Larson, *Class. Quantum Grav.* 16, 3965 (1999), who traced the passenger's view first.
