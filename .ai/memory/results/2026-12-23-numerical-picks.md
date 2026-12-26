# Which numerical method, and what the comparison taught

Date: 23 Dec 2026. Status: settled (merged with pull request 4; DOP853 with 5).

One line: use an exact solution where there is one, and where there is none change the variable before you change the algorithm.

The picks, their gains and what checked them are in [`bench/numerics/PICKS.md`](../../../bench/numerics/PICKS.md). This note keeps what it cost to learn.

- **A fixed number of nodes is not enough for the Kerr azimuth.** 48 nodes serve a sky ray, not one near the shadow's edge. The panels are now sized by the nearest singularity of the integrand, 16 nodes each.
- **Fewer evaluations can still be slower.** The sinh variable needs fewer nodes, but each costs an exponential, and used for every ray it made times from a periapsis twice as slow. c39e78f keeps it for captured rays near b_c, where it is 13 times faster. Time the built code as well as counting.
- **A bouncing Newton search** returned a wrong disc crossing on a handful of rays in tens of millions. A bracket does not prevent it. The crossing is now closed-form, with one Newton step.
- **Search for an image in ln(b/b_c − 1), not in b.** High orders sit so close to b_c that b itself has no digits left for them.
- **Wide K and E need π at full width.** A 512-bit constant spoils a 1,024-bit result without any sign of it.
- **DOP853 stands beside Dormand–Prince 5(4), and nothing calls it by default.** It gains on orbits of many periods and gives nothing for light that passes once at 1e-6. Verner's 9(8) was rejected: its error estimate drowns in rounding.
- **A new method moves pinned bits.** `tests/f64_bits.rs` was retaken for that reason once, after putting the old search back had returned the old hash. Do the same before you retake one.
