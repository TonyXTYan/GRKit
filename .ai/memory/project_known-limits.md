# Known limits and small faults

Date: 26 Dec 2026. Status: open. What an agent may trip over or be asked to mend. Those marked "checked" were tried again on `claude/dev` at e02f879.

**Digits lost**

- **`Schwarzschild::time_between`** takes a difference of two times, so a short leg at radius r is good to about the rounding of r. A leg of 2 at r = 10⁶, b = 10, comes out as 2.000004 (checked).
- **`grkit-match`'s `sweep_between`** for b ≤ 2m still loses digits on very short legs, up to about 5e-4 relative ([pull request 6](https://github.com/TonyXTYan/GRKit/pull/6)).
- **Boyer–Lindquist near a horizon** loses the digits of curvature. Kerr–Schild keeps them ([wide metric](results/2026-12-23-wide-metric.md)).

**Not certified, or refused**

- Geodesics stepped in wide types carry an estimate, not a bound.
- `Kruskal` returns NaN in certified balls on purpose: its radius is a root found in `f64`.
- Double-double arithmetic claims no bound.
- `grkit-warp`'s `horizon_radius` and `mach_cone` answer for v > 1 only. For a bubble that flies towards −x, mirror the axis yourself.

**Approximate by nature**

- **The binary metric is a superposition, not a solution.** Its residual and where it may be used are in [`docs/methods.md`](../../docs/methods.md).
- **The inspiral** lacks the spin terms beyond 2.5PN ([`pn.rs`](../../crates/grkit-methods/src/pn.rs)).

**Never tried:** a real graphics card with `grkit-render-gpu`, Safari itself, a real phone.
