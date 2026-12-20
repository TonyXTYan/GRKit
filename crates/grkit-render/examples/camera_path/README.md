# Free fall through a magnetised disc

[Watch the film](https://tonyxtyan.github.io/GRKit/#flyby) · [Download the MP4](https://tonyxtyan.github.io/GRKit/media/camera-path.mp4)

At six seconds the camera crosses the equatorial plane of a spinning black hole. The panel on the right shows the trajectory in side projection, the Boyer–Lindquist radius, the speed measured by a local zero-angular-momentum observer and the proper time on the camera clock relative to the crossing. In the panel, M represents GM/c² for length and GM/c³ for time.

## Reproduce the film

Use Linux with Rust (the repository toolchain), Bash, GCC with OpenMP, GNU Make, patch, curl, tar, sha256sum, Node.js, Python 3 with NumPy, SciPy and Pillow, ImageMagick (`convert`), FFmpeg with libx264, ffprobe and Open Sans. On Debian, `fonts-open-sans` provides the fonts. Set `OPEN_SANS_DIR` to the directory containing OpenSans-Regular.ttf, OpenSans-Semibold.ttf and OpenSans-Bold.ttf if installed elsewhere. Set `PYTHON_ART` if Pillow and NumPy are in a separate Python environment.

From the root of a GRKit checkout containing this example, run

```sh
git submodule update --init
bash crates/grkit-render/examples/camera_path/rebuild.sh
```

This CPU-intensive run needs several GB of free space. It writes `camera-path.mp4` and the poster `camera-path.jpg` to `target/camera-path/`. The film is silent, 1376 × 576 at 24 fps for 288 frames. Parallel reductions, compiler options and codec versions can change the output. Small differences in the gas can grow over time.

Run a single stage with `bash crates/grkit-render/examples/camera_path/rebuild.sh STAGE [WORK_DIRECTORY]`. Use the same work directory throughout. Choose a fresh directory for `all` or `simulate` to avoid mixing simulation runs. Subsequent stages replace their outputs.

| Stage | What it does |
| --- | --- |
| `simulate` | Download and verify Athena++, apply the four velocity perturbations in `seed.patch`, compile and evolve the torus in `fm.in` to 651 M. See `evolution.log` for progress. |
| `prepare` | Fetch and verify the sky map. Pack 218 Athena++ outputs into `gas.bin` and `times.txt`, checking the four-velocity norm. |
| `check` | Build the example and regenerate the trajectory. Check interpolation, light rays, flight and travel times. |
| `render` | Rebuild the example and trajectory. Trace the same rays through the flow at two ages. The film uses `late/` (crossing at 495 M). The paired frames in `early/` (309 M) are available for comparison. |
| `encode` | Draw the camera panel from `path.txt`, apply a centred 1:6:1 temporal blend to the rendered view, combine both panels, encode the MP4 and extract frame 74 for the poster. |

## What is simulated

- **Flight.** `flight.mjs` integrates a timelike Kerr geodesic in proper time using RK4. The dimensionless spin is 0.9, the specific energy is 1.028 and the axial angular momentum is zero. The radial turning point R(12) = 0 fixes the Carter constant. The camera travels from about 50.1 M to 12 M and back out. It aims inwards, compensating for aberration. Playback slows near the crossing while Doppler shifts use the physical velocity. The side view projects x = √(r² + a²) sin θ cos φ and z = r cos θ.
- **Gas.** [Athena++](https://github.com/PrincetonUniversity/athena/tree/5756e631ad52016aa6b8a27995c7cd955963a145) evolves a magnetised Fishbone–Moncrief torus in Kerr–Schild coordinates on a 48 × 40 × 64 grid. The grid covers radii 1.3–30 M, polar angles 0.63 to π−0.63 and all azimuths. The polar cutouts omit part of the funnel. This resolution cannot establish convergence of the turbulence. See [Athena-LICENSE](Athena-LICENSE) for the BSD terms.
- **Light.** `main.rs` uses GRKit’s camera and sky. A numerical Kerr integrator follows each ray backwards, accumulating the light travel time through vacuum and gas. It converts events to the simulation coordinates and interpolates the fluid in space and time. The emission proxy uses density, comoving magnetic energy and a temperature estimate. The transfer includes Doppler and gravitational shifts, bolometric g⁴ weighting and grey absorption. The colours, opacity, exposure and bloom are illustrative. There is no calibrated electron model, scattering or polarisation.
- **Sky.** Escaping rays sample GRKit’s seeded stars and the [Milky Way panorama](https://github.com/Stellarium/stellarium/blob/c13f4e136ecb612c7ba4ecf06a7f57fa1c6d50bf/textures/milkyway.png) by Axel Mellinger, University of Potsdam, via [Stellarium](https://github.com/Stellarium/stellarium/blob/c13f4e136ecb612c7ba4ecf06a7f57fa1c6d50bf/CREDITS.md#L321). Retain the panorama credit when redistributing. The sky has a fixed orientation and display brightness.

## Cross-checks

The `check` stage compares 600 rays per pose with GRKit’s closed-form Kerr solver. A captured ray is represented by the zero vector, so a disagreement over capture fails the comparison. The maximum accepted direction-vector difference is 0.0001. The field check uses independent quadrature for the time and azimuth transformations at grid centres. `validate.py` compares the flight with a separate Mino-time integration and tests sampled light delays against a high-accuracy SciPy integration, with a tolerance of 0.001 M for the delays.
