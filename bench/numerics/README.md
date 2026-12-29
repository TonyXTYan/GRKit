# Numerical methods, compared on the kits' own hard cases

Which root-finder, integrator, quadrature or elliptic-function algorithm suits each job in GRKit and SRKit. The kits'
library code is not changed by anything here: this directory is its own Cargo workspace, no kit depends on it, and GRKit's
CI does not build it.

`docs/methods.md` compares *physical* approximations (Born, 1PN, exact). This compares *numerical* methods that aim at the
same exact answer.

**[PICKS.md](PICKS.md)** has the outcome: the method picked for each job, the old and new code timed, and what checked each pick.

## How a method is judged

* **True error** against a reference that shares no code with the candidate: 200 to 320-bit arithmetic (MPFR), a closed form
  in 256-bit balls, or two different integrators in double-double that agree with each other.
* **Work**, counted in evaluations of the function, force or integrand (iterations and rejected steps included). Wall time is
  recorded only for the wide-precision table and, once the picks were built, by `timing/`, which overturned one choice (see PICKS.md).
* **Failures and the worst case**, not only the mean.
* **Truncation against rounding**: each explicit run is replayed with the same steps in double-double. What the replay still
  gets wrong is truncation; the rest is rounding.

Everything is `+ − × ÷ √` and the pure-Rust `libm` in the arithmetic under test, with no fused multiply-add. Bit identity
across machines was not tested here; it is inferred from that.

## Run it

```sh
cargo test --release                 # kit copies match the kits; every tableau converges at its published order
cargo run --release --bin roots_light    # light delay: circles, rides, steered thrust
cargo run --release --bin roots_orbit    # Kepler, disc crossings, lensed images, ISCO
cargo run --release --bin orbits         # two bodies, three bodies, 1PN (about two minutes)
cargo run --release --bin geodesics      # or one of: mino bl sphere horizon merger
cargo run --release --bin long_orbits    # GRKit's two steppers as built, and Verner's (about three minutes)
cargo run --release --bin quadrature
cargo run --release --bin special
python3 check_disc.py                    # mpmath's word on the disc crossings
```

Each writes CSV files into `results/`, which hold the runs of 23 December 2026: GRKit `claude/dev` at 4479c85, SRKit `main` at
e43cb08, and SRKit's repaired searches at 9b4e8b2 and e3032d5; `long_orbits.csv` is later, with pick 13 built. `tools/tableaux.py` writes `src/tableaux.rs`.

The GRKit crates are taken by path, so a run now times the methods picked here as the kit's own. For the old ones, check out 714a5e3.

## What is in `src`

| File | Holds |
|---|---|
| `roots.rs` | bracketed Newton as the kits have it, repaired, and with the step tested first; rtsafe; Newton with a minmax guard; Brent; Chandrupatla; ITP; TOMS 748; Ridders; bisection |
| `ode.rs` | embedded Runge-Kutta with GRKit's controller, Bulirsch-Stoer (ODEX control), Gauss-Legendre collocation, symplectic splittings and compositions |
| `tableaux.rs` | Dormand-Prince 5(4), Tsitouras 5(4), DOP853, Verner 9(8), in double-double |
| `quad.rs` | Gauss-Kronrod 15 and 21 with both error estimates, tanh-sinh, Gauss-Legendre |
| `real.rs` | double-double and an operation counter, both implementing GRKit's `Real` |

## Limits

* The f64 constants of a ray (its roots) are taken as exact in the quadrature runs, so those errors are the rule's alone.
* `kerr_phi_rules.csv` makes 48 fixed nodes look enough for the Kerr azimuth. On the renderer's own integrand they are not: see
  PICKS.md.
* `mino` and `bl` use one bound orbit (`a = 0.9`, `r` from 6 to 10); `long_orbits` uses five, and one in Kottler's metric.
* `sphere` ends where the angle is read, and its floor near the critical ray is the rounding of `b` itself.
* The binary-metric rays use one binary on a circular orbit, 12 M apart, 65 rays.
* The radial azimuth of a Kerr ray by Carlson's `R_J` is written only for four real roots; captured rays need a complex `R_J`.
* The AGM enclosures in `special.rs` overlap the kit's in every case run. Their tail bound is argued in a
  comment there; the kit's own version of it is proved in Lean (PICKS.md).
* Not run: Wisdom-Holman splitting for planets, multistep methods, Verner's 8(7), any GPU or f32 case.

## Sources

Dormand and Prince 1980; Tsitouras 2011; Hairer, Nørsett and Wanner, *Solving ODEs I* (DOP853, ODEX); Verner 2010; Yoshida
1990; Suzuki 1990; Kahan and Li 1997; Blanes and Moan 2002; Mikkola and Tanikawa 1999; Hellström and Mikkola 2010; Jorba and
Zou 2005; Brent 1973; Chandrupatla 1997; Oliveira and Takahashi 2020 (ITP); Alefeld, Potra and Shi 1995 (TOMS 748); Markley
1995; Conway 1986; Gralla and Lupsasca 2020; Carlson 1995; Bulirsch 1965; Piessens et al. 1983 (QUADPACK); Takahasi and Mori
1974 (tanh-sinh).
