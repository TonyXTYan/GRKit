# Session notes: Kerr camera (17 Dec 2026, Claude)

- Branch `claude/kerr-render-2026-12-17` off `claude/dev` c10571c.
- Pitfalls met and fixed: Legendre Π with a large negative characteristic cancelled for rays near the axis
  (rewritten with χ = ψ − K so the characteristic is positive); descending-Landen table overflowed for m near 1
  (12 → 32 levels); the mpmath oracle needed synthetic division of R by (r − r₄) and breakpoints at √gap.
- Near-critical rays: compare against the oracle only beyond the ray's own conditioning (re-trace with the
  direction moved by 1e-15), because f64 input rounding is amplified by e^(γ n).
- Remainder quadrature tolerance 1e-11 was only 20% faster than 1e-13, so 1e-13 stays.
