# Checks in SymPy, and optional twins in Wolfram

A second, independent route beside the Lean proofs. Lean proves a formula about real numbers. These checks derive the formula again from the physics with SymPy, then compare the kit's *compiled code* with high-precision mpmath numbers that share no code with it.

```sh
python3 -m pip install sympy mpmath
python3 oracle/cas/run.py            # builds the probe, runs everything, about 20 s on four cores
python3 oracle/cas/run.py ELL KER-3  # only checks whose ID starts so
```

`probe/` is a small Rust program that calls the kit's public functions, one per line of input. It is its own workspace, so the kit's build, tests, lockfile and CI never see it. Nothing here runs in CI, and the kit never depends on it.

| File | Checks |
|---|---|
| `checks/elliptic.py` | `ELL`: Legendre's integrals as Carlson's, the duplication theorem, the truncated series, Landen's transformation, Jacobi's functions |
| `checks/kerr.py` | `KER`: a camera ray's constants and potentials from the Kerr metric, the radial and polar integrals, disc crossings, the quartic, bound orbits |
| `checks/curvature.py` | `CUR`: Ricci and Kretschmann of every metric, Kerr–Schild coordinates, a boosted hole, the spline |
| `checks/lensing.py` | `LEN`: weak-field bends to third order, Schwarzschild's azimuth, SRKit's patch, rings and dark discs, the thin disc's flux, circular orbits |
| `checks/post_newtonian.py` | `PN`: TaylorT4's coefficients from the binding energy and the flux, the orbit's radius |
| `checks/wide_types.py` | `NUM`: every ball holds the true value, double-doubles stay in their 106 bits, fixed point is exact, the arrival ladder decides rightly |

What is taken from the literature and not derived here: the post-Newtonian binding energy and flux themselves (sources in the file). What is only numerical: a check with `code=` and no `sympy=`.

## Known faults these checks point at

They print a note and do not fail, so that the kit can be fixed on its own branch. The note goes when the fault does.

- **`TaylorT4::coefficients`, a₄** leaves out `(1/16) Σ (mᵢ/M)²χᵢ²`, the 2PN flux from each spin's own field (Mikóczi, Vasúth & Gergely 2005, eq. 9c). The equation the kit follows (Santamaría et al. 2010, A3) leaves it out too. Largest for spins of 1: 1/32 at equal masses, where it moves the wave's phase by 0.08 rad between x = 0.05 and 1/6 (a leading-order estimate); 0.01 rad for SXS:BBH:0305.
- **`Fixed::from_f64`** shifts by the wrong amount below 2⁻³³² or so in a release build (`1e-100` becomes `1.16e-23`; a debug build panics), and wraps silently above 2¹²⁷ (`1e40` becomes `1.3e38`), where its description promises a panic. Only the benchmark calls it.
- **`dyadic_to_f64`** is described as correctly rounded for any input, but rounds twice when the result is below 2⁻¹⁰²², so it can be one step (4.9e-324) off.
- **`Mag::to_f64_up`** rounds to nearest, not up, below 2⁻¹⁰²². Reports only.

Limits, not faults: `shift::isco` loses figures at small spin (1e-8 at worst, near |a| = 1e-8), `ell::rj` when its last argument is far below the others (1e-13; no caller does that), `Jac::pi_w` within 1e-12 of m = 1 (2e-12), and double-doubles beyond about 1e±300.

## Wolfram

Optional. `wolfram/*.wl` repeat the checks that gain most from a third system, by another route where there is one. Whoever has a licence can run them all:

```sh
python3 oracle/cas/run.py --references                # only after a change to the kit's elliptic functions
wolframscript -file oracle/cas/wolfram/run.wl
```

`wolfram/STATUS.tsv` says which have been run, when and how far. No result rests on Wolfram alone: every twin has a SymPy or mpmath check above it.

## The count

`python3 oracle/cas/run.py --count path/to/coverage.tsv` sets these checks beside the Lean proofs' coverage map (`PhysLibRelativity/Kits/coverage.tsv` in `physlib_Relativity`). On 23 Dec 2026, for GRKit's functions:

| Lean status | all | sympy | code | sympy or code | wolfram written | wolfram run |
|---|---|---|---|---|---|---|
| proved | 124 | 1 | 13 | 13 | 0 | 0 |
| part | 10 | 5 | 6 | 6 | 0 | 0 |
| open | 119 | 61 | 118 | 118 | 19 | 19 |
| unsuited | 121 | 3 | 3 | 3 | 2 | 2 |
| plumbing | 82 | 0 | 0 | 0 | 0 | 0 |
