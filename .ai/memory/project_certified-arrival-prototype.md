# Certified Schwarzschild arrival on SRKit's integer clocks (prototype)

Date: 17 Dec 2026. Status: prototype (branch `claude/certified-arrival-2026-12-17`, crate `grkit-arrival`).

- Tony asked (17 Dec 2026) whether GRKit uses SRKit's U384–1024 exact clocks, then "yes prototype" to a certified arrival check.
- Why not integers: a Schwarzschild time of flight is transcendental, so the flat-space trick (sign of an integer quadric) does not carry over. Instead: enclose `c Δt` in an interval certain to hold it, then decide against whole ticks exactly (`n c ≥ ⌈T_hi f⌉` arrived, `n c < ⌈T_lo f⌉` not yet, otherwise narrow and retry). Ticks are Schwarzschild time `t` in an SRKit `Timestamp<N>`.
- How: f64 intervals with one-ULP outward rounding; Taylor series (order 8) with interval coefficients and a Lagrange remainder for the integrals; turning rays parametrised by periapsis (`b² = r_p³/(r_p − 2m)`, no libm), monotone rays integrated in `r`; brackets certified by the intermediate value theorem. Uniqueness of the ray per order is assumed, as in `grkit-schwarzschild`.
- Kept standalone: the interval type is private, so it does not clash with the number-types work (balls on bnum, MPFR/Arb), which should replace it.
- Tested: enclosures hold the 40-digit oracle b and c·t for the GR-06 images plus one order-3 ray near the photon sphere (where the f64 closed form is 2e-12 low); decisions flip on exactly the predicted nanosecond tick; flat space (m = 0) agrees with SRKit's `stationary_signal_arrived` tick for tick; blocked images by surface radius.
- Cost: 25–60 ms per image at 1e-6, 50–145 ms at 1e-10, 0.2–0.6 s at 1e-14 (width floors near 1e-13 from the bracket). Next step if kept: use the f64 closed forms and certify only rays whose arrival is within their error of a tick.
