# grkit-metric: units, signature and the shared metric interface

Date: 17 Dec 2026. Status: in use on `claude/dev`; a recommendation, not yet confirmed by Tony (PLAN.md still lists units as open).

- Units: geometrised, G = c = 1; M, a, Q are lengths, Λ a length⁻². SI only at the edges.
- Signature (−, +, +, +). Covariant momenta; H = ½ g^{μν} p_μ p_ν = −μ²/2.
- Interface: `Metric::components<T: Real>` written once, generic over the scalar; derivatives by forward-mode duals (exact to rounding), not finite differences. Christoffels, curvature and the geodesic RHS come from it.
- Every closed form is checked against an independent computation (oracle CSV from mpmath, or the field equations).
- Why: one interface lets lensing, orbits and rendering share every metric; duals avoid step-size tuning and make curvature checks tight enough (1e-11) to catch sign errors.
