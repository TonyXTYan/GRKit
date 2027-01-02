# Checks in SymPy, and optional twins in Wolfram

A second, independent route beside the Lean proofs. Lean proves a formula about real numbers. These checks derive the formula again from the physics with SymPy, then compare the kit's *compiled code* with high-precision mpmath numbers that share no code with it.

```sh
python3 -m pip install sympy mpmath
python3 oracle/cas/run.py            # builds the probe, runs everything, about a minute on four cores
python3 oracle/cas/run.py ELL KER-3  # only checks whose ID starts so
```

`probe/` is a small Rust program that calls the kit's public functions, one per line of input. It is its own workspace, so the kit's build, tests, lockfile and CI never see it. Nothing here runs in CI, and the kit never depends on it.

| File | Checks |
|---|---|
| `checks/elliptic.py` | `ELL`: Legendre's integrals as Carlson's, the duplication theorem, the truncated series, Landen's transformation, Jacobi's functions |
| `checks/kerr.py` | `KER`: a camera ray's constants and potentials from the Kerr metric, the radial and polar integrals, disc crossings, the quartic, bound orbits |
| `checks/curvature.py` | `CUR`: Ricci and Kretschmann of every metric, Kerr–Schild coordinates, a boosted hole, the spline |
| `checks/bridges.py` | `BRI`: Kruskal's chart, the white hole's outflow, radial fall with charge and the shift at a horizon, the matter, tides and null-energy integral of a throat |
| `checks/lensing.py` | `LEN`: weak-field bends to third order, Schwarzschild's azimuth, SRKit's patch, rings and dark discs, the thin disc's flux, circular orbits |
| `checks/measured.py` | `MEA`: slopes and correlation of a hole's radii from its mass and spin. `CNV`: every tensor worked out from −g, and the signs of Riemann and Ricci from their definitions |
| `checks/methods.py` | the methods that replaced searches. `NUM-6`: a root without derivatives. `NUM-7`: the 200 order conditions of DOP853 on the stored decimals, and the compiled step's order. `ELL-7`, `ELL-8`: Jacobi functions and complete integrals from arithmetic-geometric means, with the bounds. `KER-10`, `KER-11`: disc radii in closed form, azimuths in panels sized by the singularities, rays that graze the photon orbits. `LEN-10`: images up to order 205, captured rays by the photon sphere |
| `checks/post_newtonian.py` | `PN`: TaylorT4's coefficients from the binding energy and the flux, the orbit's radius |
| `checks/warp.py` | `WRP`: a warp bubble's profiles, the Einstein tensor of flat slices with any flow, energies, the centre, the horizon and the Mach cone, rays and dust |
| `checks/exotic.py` | `EXO`: what an observer sees of a white hole and of a warp bubble: the path through the horizons, the sweep without roots, the shift of what comes out, light in a moving medium and who can see whom, a trip from rest to rest |
| `checks/falling.py` | `FAL`: a hole that moves in isotropic coordinates, and two holes each in the field of the other: that everything of first order after Newton comes out, the metric and a body's motion in it in 45 digits; and that a fluid of such bodies is the usual thin disc far from light's speed, and that friction's heat is what it takes from the motion |
| `checks/clouds.py` | `CLO`: gas that holds itself together: balls in balance by Newton and by Einstein in 20 digits and the last one that is stable, the waves between two cells, how two clouds begin, and that on the cells gravity pushes and heats nothing that it should not |
| `checks/generator.py` | `GEN`: energy out of a spinning hole by a capsule that turns into two flashes of light: what each is worth, which light gets away, the brink, the first law, the 29.3%, and a whole game of the lab in 40 digits |
| `checks/waves.py` | `WAV`: a weak wave past the Earth: that it solves Einstein's equations to first order, free masses and rock in it, light along an arm of any length, the quadrupole wave and power of a drawn source with its smoothing, two directions from three detectors, and the sum over distance and phase |
| `checks/wide_types.py` | `NUM`: every ball holds the true value, double-doubles stay in their 106 bits, fixed point is exact, the arrival ladder decides rightly |

What is taken from the literature and not derived here: the post-Newtonian binding energy and flux themselves (sources in the file). What is only numerical: a check with `code=` and no `sympy=`.

## Limits these checks point at

Limits, not faults: `shift::isco` loses figures at small spin (1e-8 at worst, near |a| = 1e-8), `ell::rj` when its last argument is far below the others (1e-13; no caller does that), and double-doubles beyond about 1e±300.

## Wolfram

Optional. `wolfram/*.wl` repeat the checks that gain most from a third system, by another route where there is one. Whoever has a licence can run them all:

```sh
python3 oracle/cas/run.py --references                # only after a change to the kit's elliptic functions
wolframscript -file oracle/cas/wolfram/run.wl
```

`wolfram/STATUS.tsv` says which have been run, when and how far. No result rests on Wolfram alone: every twin has a SymPy or mpmath check above it.

## The last run

On 2 January 2027 all 75 checks passed: 424 identities simplified to 0, and 51,331 numbers of the compiled code agreed.

## The count

`python3 oracle/cas/run.py --count lean/coverage.tsv` sets these checks beside the coverage map of the Lean proofs in [`lean/`](../../lean/README.md). On 2 Jan 2027, for GRKit's functions:

| Lean status | all | sympy | code | sympy or code | wolfram written | wolfram run |
|---|---|---|---|---|---|---|
| proved | 285 | 93 | 152 | 157 | 27 | 27 |
| part | 39 | 21 | 28 | 30 | 7 | 7 |
| open | 123 | 35 | 37 | 53 | 6 | 6 |
| unsuited | 194 | 4 | 11 | 12 | 2 | 2 |
| plumbing | 202 | 5 | 8 | 9 | 0 | 0 |

Private functions that the map names are counted. `Ball::from_f64` and `excess_time_log` are checked here and not in it.
