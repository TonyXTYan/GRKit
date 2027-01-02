# grkit-methods

One interface for GRKit's methods, each tagged as **exact**, **approximate** or **data**, with its evaluation, its
domain and its predicted error, so nothing approximate passes as exact. The maths, the measurements and what is
inferred rather than tested: [`docs/methods.md`](../../docs/methods.md).

| Item | Where |
|---|---|
| The tag (`MethodInfo`, `Kind`, `Evaluation`), `Validity` at an input, JSON for renderer metadata | `method` |
| Light bending, `Deflection` and `EinsteinRing`: exact Schwarzschild and Kerr; approximate Born `4M/b`, SRKit's gravity patch (not general relativity), thin-lens ring; domains set by a tolerance on the predicted error | `lens` |
| Two or more holes by superposed boosted Kerr–Schild metrics (approximate), inertial or Kepler-circle worldlines, the vacuum residual `√\|R_μν R^μν\|/√K` | `binary` |
| A ray through any Cartesian metric, launched by coordinate velocity | `rays` |
| SXS numerical-relativity runs as data (CC-BY 4.0, `data/sxs/`): strain modes, horizon tracks, remnant, the import's checks | `sxs` |
| Kerr quasi-normal modes by Leaver's continued fractions (exact, with a truncation estimate) | `qnm` |
| The whole (2, ±2) signal of two holes with aligned spins, IMRPhenomD, in time (approximate: a fit to simulations) | `phenom_d` |
| Two holes into one on that signal's orbit, and a fast way to follow light round them (approximate) | `coalescence` |
| Two holes each in the field of the other, and bodies without weight that fall round them (approximate) | `nested`, `falling` |
| That gas as a flat fluid with pressure and friction (approximate) | `fluid` |
| Where there can be gas round those two, and how its light is shifted (a picture, no fluid) | `gas` |
| TaylorT4 inspiral to 3.5PN (approximate), matched to an SXS run; PN-driven binary metric | `pn`, `pn_match` |

Tested (`cargo test --release -p grkit-methods`, 57 tests, two minutes): each approximate lens method within its
tolerance inside its domain and matching its predicted error; the binary with one mass zero bit-for-bit exact Kerr;
a boosted hole Ricci-flat to 1e-15; the binary's residual falling as M/d; its rays converging to exact Kerr near a
hole (as m₂/d) and to the total mass far away (as B⁻⁴); the SXS runs' remnants against published fits, their
ringdown against the remnant's Kerr quasi-normal mode, their waveform energy and kick; the QNM solver against the
`qnm` package, the Berti–Cardoso–Will fits and Leaver's values; TaylorT4 against both runs' early phase; IMRPhenomD against LALSimulation and
both runs; the light round the merging holes against the general integrator.

`cargo run --release -p grkit-methods --example sxs_checks` prints the SXS checks; `qnm_check` and `pn_check` print
the QNM and PN comparisons.

`cargo run --release -p grkit-methods --example measure` prints the tables in `docs/methods.md`.
