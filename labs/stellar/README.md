# The stellar collision lab

**[Open the lab](https://tonyxtyan.github.io/GRKit/lab/stellar/)**

Three stellar encounters, a compact remnant, a tracer model and a black hole merger. What each part rests on:

| Part | Gravity | From |
|---|---|---|
| Gas collision | Newton's | saved runs of `hydro/sph.cpp`, played back |
| Compact remnant | Einstein's: the exterior of one hole at rest, exact | rays worked out in the page, `gr/gr.mjs` |
| Tracer toy | Newton's, with the delay of light in flat space | `sr/sr.mjs`, held to SRKit |
| Binary merger | an approximate metric of two holes fitted to a simulation, then Kerr's | GRKit's renderer |

SRKit's own gravity (`srkit-gravity`, a patch to special relativity) is in none of them.

It is a lab with a page, controls and a style of its own, unlike the others in `labs/`, which are files for `labs/kit/`. It was a repository of its own, [demo_stellar_collision](https://github.com/TonyXTYan/demo_stellar_collision), until 31 December 2026, and its history up to commit f892895 is there.

| Here | What |
|---|---|
| `site.mjs` | writes both pages into the site; `labs/tools/pages.mjs` calls it |
| `index.html`, `style.css`, `app.mjs`, `hydro-view.mjs` | the lab |
| `hydro/` | the solver, the playback, the projection and the photosphere; [how the gas is computed](hydro/README.md), [the runs](hydro/RUNS.md) |
| `gr/` | [the compact remnant](gr/gr-model.md) |
| `sr/` | [the tracer toy](sr/README-SR.md), and SRKit's bundle |
| `metric/` | an adapter for rays through a metric given on a grid of times, used by no page |
| `merger/` | the merger's page |
| `tools/` | `pack_replay.py` packs a run, `remnant.py` measures what is left bound, `thumb.mjs` makes the card's picture |

The saved runs, 38 MB, are on the branch `assets-only` in `media/stellar/`, with checksums. The tests take them from the commit in `assets-only.lock`, or from the folder in `STELLAR_DATA`.

## Run it

From the top of the repository, `labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site`, then open http://localhost:8000/lab/stellar/. The checks, as `.github/workflows/stellar.yml` runs them:

```sh
cd labs/stellar
g++ -O3 -fopenmp -std=c++17 -Wall -Wextra -Werror hydro/sph.cpp -o /tmp/sph
python3 -I tests/hydro_checks.py /tmp/sph /tmp/checks --quick   # Sod, Sedov, Lane-Emden (full: drop --quick)
python3 -I tests/check_validation_edges.py                      # needs numpy
python3 -I tests/check_replays.py hydro/scenarios.json "$(node tests/data.mjs)"
SRKIT_BUNDLE=sr/vendor/srkit-0.3.0.js node hydro/optics.test.mjs
node hydro/replay.test.mjs && node tests/viewer-smoke.mjs
node gr/gr.test.mjs && node gr/grkit.test.mjs                   # the second needs labs/tools/build_wasm.sh
SRKIT_BUNDLE=sr/vendor/srkit-0.3.0.js node sr/sr-test.mjs && node sr/sr-controls-test.mjs && node metric/null-ray.test.mjs
node --test tests/site.test.mjs                                 # ids, addresses, credits, contrast
```

The pictures keep a dark background in every style, because their colour scales start at black where there is no gas.

**Copy a link** in the bar gives an address with the settings that differ from the usual ones, such as `?scenario=offaxis&right=photosphere&t=0.4`. `?look=academic` opens a page in the Academic style, and `?srkit=1` is described under the tracer toy.

## The parts

### Binary merger

[Open the renderer](https://tonyxtyan.github.io/GRKit/lab/stellar/merger/) or [fly there](https://tonyxtyan.github.io/demo_GRKit_first_person/?scene=merger). The page is the view without a cockpit. Scrub the timeline or select Inspiral, Merger or Remnant. Use **I** for field of view, exposure, sampling, frequency shift and a clean PNG export. **Shift H** hides the controls. **H** opens the guide.

Reference playback uses WebGL 2 or WebGPU with precomputed ray maps. Live observers require WebGPU. The visualisation uses an approximate two-hole metric fitted to SXS:BBH:0305 and blends to a Kerr remnant. The phase label estimates the travel time from the centre. The Milky Way panorama is by Axel Mellinger, University of Potsdam, via Stellarium.

The run is [SXS:BBH:0305](https://doi.org/10.5281/zenodo.13182440) (doi 10.5281/zenodo.13182440), by the **SXS Collaboration**, licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The data are **modified**: GRKit resampled the run's masses, spins and horizon tracks, and the ray maps this page plays are computed from them. Keep this credit on exported stills and recordings.

The page's own source and controls are in `merger/`. The rendering engine and its ray maps are those of the flight scene: the page loads a versioned manifest from `/demo_GRKit_first_person/merger-runtime.json` on the same host, validates the file name and checks the script using SHA-384 subresource integrity. It never loads the cockpit. Without the shared renderer the rest of the lab still works, and the page offers the flight link. GRKit's other merger, [Two black holes merge](https://tonyxtyan.github.io/GRKit/lab/merger/), works its sky out from any masses and spins and has the wave.

To check the two together, serve this site as `/GRKit/` with the published flight scene beside it as `/demo_GRKit_first_person/`, and run `node tests/merger-view.cjs` where Chromium and Playwright are available.

### Ordinary stars: gas collisions
The default panel replays **three Newtonian SPH calculations** run offline with `hydro/sph.cpp` (adaptive
smoothing lengths with grad-h terms, octree gravity, Balsara-switched shock viscosity, leapfrog time steps):

- **Head-on:** two identical n = 1.5 polytropes, 40 000 particles each, colliding along their line of centres.
- **Grazing, equal:** the same stars (20 000 particles each) on a parabolic orbit with periastron 0.5 R.
- **n = 3 meets n = 1.5:** a Sun-like n = 3 star (20 000 particles) and a 0.6 M, 0.6 R n = 1.5 star (12 000) on a
  parabolic orbit with periastron 0.4 R.

The browser draws 16 384 of the particles, each with its kernel integrated along the line of sight (WebGL2 at
screen resolution, CPU fallback), and interpolates between saved frames with cubic Hermite splines in position
and velocity. Frames are denser where the motion is not ballistic. The right panel shows gas temperature, a
grey photosphere estimate, which star the gas came from, or its original depth (mixing). **Light-travel time**
applies the finite-c view to every gas particle: each is drawn where it was when the light now arriving left it,
solved per particle on its Hermite worldline and checked against SRKit's `Worldline.send`. The physical light
speed is 686 √(GM/R) for the Sun, so the slider goes down to an illustrative value just above the fastest gas.
The light curve below the panels is the isotropic-equivalent luminosity of the photosphere estimate. Method,
checks and limits are in `hydro/README.md`; the exact runs are in `hydro/RUNS.md`.

### Tracer toy: fast SR optics
Opaque photospheres provide a visible stellar surface; their displayed radii and textures are illustrative, not computed hydrodynamic densities. Behind the surfaces are faint trails from a pressureless Newtonian tidal-tracer model, with a fixed observer and the flat light-cone condition on piecewise linear worldlines. This is not a fluid merger: no pressure, shocks, opacities or physical stellar time scale. The optical speed is deliberately scaled down so the timing shift is legible. The default browser build is standalone. Add `?srkit=1` to use the pinned public MIT SRKit WASM bundle for the arrival cache. The default is faster for this fixed-observer case. The SRKit path and direct JS path produced identical sampled scenes; both use the same retarded drawing kernel. Third-party license, source and exact hashes are documented under `sr/`.

The gas panel applies the same light-travel-time idea to the SPH particles; this one stays as the simplest illustration of it.

### Compact objects: strong-field control
A stationary Schwarzschild exterior with orbiting test emitters. The optical panel includes two image orders, gravitational flight time, and (by default) the frequency ratio g of each image as blackbody colour with g⁴ brightness; g agrees with GRKit's redshift code to 6 × 10⁻¹⁶ (`gr/gr-model.md`). The emitting rings are illustrative, not hydrodynamics; this is a validation/control scene, not a binary merger. It has a quadrature of its own in JavaScript and asks nothing of GRKit's module; `gr/grkit.test.mjs` holds its rays to GRKit's closed form (265 rays, impact parameter within 10⁻⁴ GM/c²).

`metric/null-ray.mjs` is a separate offline adapter: the Hamiltonian is `H = g^{μν}(t,x) p_μ p_ν / 2` and the sampler must provide the inverse metric and its four first derivatives in one known chart. Unlike the remnant, the adapter advances time along the ray and doesn't assume conserved coordinate energy. Its analytic time-dependent FLRW test checks trajectory, redshift and preservation of the null constraint. It is a fixed-step verification kernel, not a production AMR ray tracer; it does not load numerical-relativity data or model emission, absorption or scattering.

The [Einstein Toolkit GW150914 example](https://www.einsteintoolkit.org/gallery/bbh/index.html) distinguishes a lightweight diagnostic/subset release from the full multi-terabyte spacetime output. The [SXS BBH 3995 release](https://data.caltech.edu/records/3y7j6-01w96) lists horizons and waveforms; those can show a coordinate history or strain but cannot substitute for a 4D metric along the rays. For neutron stars, also require time-matched fluid emissivity/opacity or a clearly labelled illumination model. The next GR milestone is one short replay backed by contiguous metric snapshots with documented interpolation, not live GR hydrodynamics or superposed Schwarzschild metrics.
