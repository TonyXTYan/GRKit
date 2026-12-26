# One interface for exact, approximate and data methods

Date: 21 Dec 2026. Status: accepted by Tony ("Yes, start it", 21 Dec 2026, on the proposal of one spacetime interface
with every method tagged by what it is and where it holds); first two steps built on `claude/dev`. Details:
`docs/methods.md`, `crates/grkit-methods/README.md`.

- Every method carries a tag: kind (exact / approximate / data), evaluation (closed form, quadrature, integration,
  table), domain, leading error, reference, parameters; `validity(input)` answers inside (with a predicted signed
  relative error) or outside (with a reason). Renderer meta files carry the tag under `"method"`.
- An approximate method's domain is set by a tolerance on its predicted error, and a test measures its error
  against an exact method inside that domain. Born at 1%: |b| ≥ 296 M (a = 0), not "b > M". SR patch: b ≥ 141 M.
  Thin-lens ring: ρ_o ≥ 5422 M (error −(15π/64)√(M/ρ_o), derived).
- Binary: superposed boosted Kerr–Schild, approximate, domain separation ≥ 10 M_total; vacuum residual measured to
  fall as M/d (about 1.6 M/d at the midpoint, 0.34 M/d near a hole); orbits prescribed (inertial or Kepler).
- Not started: PN/EOB waveforms, SXS import (the first `Data` method), wiring the binary into the renderer. Since done, later the same day, but for EOB waveforms.
