# DOP853 for long orbits

24 December 2026. [Pull request 5](https://github.com/TonyXTYan/GRKit/pull/5).

- **Built:** `ode::integrate_high_order`, `geodesic::trace_high_order`, `KerrNewman::integrate_mino_high_order`, beside the old stepper, which stays the default.
- **Checked:** order conditions, events, backward runs, and bound Kerr orbits against the closed form over 200 radial periods: 3 to 6 times fewer evaluations at 1e-6, 5 to 8 at 1e-8.
- **Dropped:** Verner 9(8). It needs fewer evaluations still, but stalls at tight tolerances. Keep DOP853 at 1e-14 or above for the same reason.
- All 200 order conditions were proved in Lean two days later ([pull request 13](https://github.com/TonyXTYan/GRKit/pull/13)).
