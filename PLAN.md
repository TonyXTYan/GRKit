# GRKit: what to build (draft plan)

15 Dec 2026. A plan for Tony to review, not code. Tony (call, 15 Dec): "create a GR kit repository, private for now, and then we plan what should we build in it."

Tags: **[checked]** read in the code or computed here (says how). **[closed form]** a standard result from the literature, not re-derived here. **[inferred]** argued, not tested.

## 1. What GRKit is for

GRKit is SRKit's curved-spacetime sibling. It covers what SRKit's flat spacetime cannot:

- horizons, ergospheres, photon spheres and the innermost stable circular orbit;
- motion of bodies and of light near a black hole or a compact star, including capture, plunge and strong lensing;
- clocks and observers in curved spacetime: static, zero-angular-momentum, orbiting, falling;
- what such an observer sees: the shadow, the lensed sky, Einstein rings and the redshift of every ray.

**Where SRKit stops.** SRKit's `srkit-gravity` (branch `claude/gravity-2026-12-15`, not yet on SRKit `main`) is "a gravity patch to SR, not GR" (Tony, 15 Dec): one global inertial frame, Newtonian or first post-Newtonian forces, light through a refractive index. The game plan's `GRAVITY_SCALES.md` §0 puts its limit at a potential of about `GM/(rc²) ≈ 0.1`. How fast the patch goes wrong, for light passing a Schwarzschild hole of mass M at impact parameter b [checked: the exact deflection integral, midpoint rule with 2×10⁵ points, about four figures; it converges to the second-order series 4M/b + 15πM²/(4b²)]:

| b / M | exact deflection | weak-field 4M/b | patch error |
|---|---|---|---|
| 1000 | 0.004012 rad | 0.004000 | 0.3% |
| 100 | 0.04122 | 0.04000 | 3% |
| 10 | 0.5904 | 0.4000 | 32% low (exact is 48% above it) |
| ≤ 5.196 (= 3√3) | captured | finite | the patch has no capture at all [closed form] |

So anything a player flies near, or sees through, closer than about 100 M is GRKit's.

## 2. What already exists (SRKit `main` e5b54d5) [checked: read the code]

- **`srkit-gr`**: closed-form scalars, SI units, `no_std`, pure-Rust `libm`, 1,651 lines. Modules `schwarzschild` (radii, static clock rate, redshift between static radii, circular orbits), `kerr` (horizons, ergosphere, frame dragging, ZAMO clocks, photon orbit, ISCO with energy, angular momentum, clock rate, accretion efficiency, extractable energy), `weak_field` (Shapiro delay, deflection, Einstein angle, clock offsets), `hawking` (temperature, entropy, power and lifetime under a named emission model), `newtonian`.
  - Checked by 24 oracle rows (SR-40 to SR-43, SR-47 to SR-49, SR-53 to SR-65, DT-19 to DT-22) and 1,400 values cross-checked with mpmath at 120 digits; worst error 7.4e-16.
  - Its README puts geodesics, ray tracing and metric algebra out of scope, pointing to EinsteinPy, KerrGeodesics/KerrGeoPy, Gyoto and AART. That out-of-scope list is roughly GRKit's scope.
- **Bindings**: `srkit-wasm` exposes it as one dispatch function `gr(code, a, b, c, d)` with 18 codes; the JavaScript wrapper is `SRKit.gr` (`kerrIscoRadius`, `hawkingLifetime`, ...).
- **Who uses `srkit-gr`** [checked: grep, not run]: SRKit's own `srkit-wasm`, `srkit-core/tests/oracle.rs`, `tools/test_js.js` and `site/index.html`; in the SR game repo, alpha 4.1 (`src/core/cosmic.js`, `src/feat/mints.js`, their tests and `tools/pacing-model.js`). A separate thread is checking this list more carefully.
- **`srkit-gravity`** (branch): `kepler` (universal-variable two-body propagation), `nbody` (symplectic, optional 1PN Einstein-Infeld-Hoffmann terms), `view` (retarded position, aberration and Doppler of each body). Instantaneous gravity in one global frame.

## 3. Scope, in layers

Each layer is usable alone. Black holes first: Schwarzschild, then Kerr.

### L1. Spacetimes and observers
- Schwarzschild and Kerr metrics in Boyer-Lindquist and Kerr-Schild coordinates (Kerr-Schild has no coordinate singularity at the horizon, so a ray or a ship can cross it) [closed form].
- Constants of motion: energy E, axial angular momentum L, Carter constant Q.
- Orthonormal frames (tetrads) for static, ZAMO, circular-orbit and freely falling observers, and a boost of any of them. A camera is a tetrad. This is where SRKit plugs in: inside one tetrad, local physics is special relativity [closed form].

### L2. Geodesics, in closed form where possible
- Schwarzschild: orbits of light and of massive bodies through Weierstrass elliptic functions, for every class (bound, scattering, plunging, captured) [closed form].
- Kerr: bound timelike geodesics in Mino time with Jacobi elliptic functions (Fujita and Hikida 2009; van de Meent 2020), and null geodesics in closed form (Gralla and Lupsasca 2020) [closed form].
- Proper time and coordinate time along each geodesic, evaluated at any parameter, never stepped. That matches SRKit's rule that proper time is piecewise-analytic [inferred: feasible with Carlson's symmetric elliptic integrals in pure Rust, which keeps the `libm`-only determinism; not yet tried].
- A numerical integrator only as an independent check in the tests.

### L3. Seeing: ray tracing for a camera
- For a camera (tetrad) at a point: for each pixel direction, the ray's fate (captured, or escapes to a direction on the far sky), its redshift factor g, and its travel time.
- Output as a lookup table over the camera's sky, so a renderer remaps a sky or a cube map in one pass, as the first-person demo already remaps for aberration [inferred: the same shader approach extends; the table depends on the camera's radius, inclination and velocity, so it needs caching or interpolation].
- Shadow outline: critical impact parameter 3√3 M for Schwarzschild; Kerr's from the Bardeen curve [closed form].
- Thin disk images (Page-Thorne or a simpler emissivity) as a later step.

### L4. Worldlines that are not geodesics
- A ship with thrust near a hole, a hovering station (its proper acceleration). Later: these need integration or piecewise approximations, and the plan is unsettled [inferred].

### L5. Matching the gravity patch
- Tests that GRKit and `srkit-gravity` agree to first order where both apply (deflection, Shapiro delay, clock offsets), and a table of where they part (like §1).

**Out of scope** (for now): numerical relativity, gravitational waves and perturbations, charged holes, cosmology (`srkit-flrw` in SRKit), metric algebra in general.

## 4. What to do with `srkit-gr`

| Option | What happens | Cost |
|---|---|---|
| A. Keep it in SRKit; GRKit depends on it | `SRKit.gr` keeps working; GRKit reuses its scalars and adds geodesics | Two homes for general relativity |
| B. Move it to GRKit; SRKit depends on GRKit | One home for GR | SRKit's JS bundle then needs GRKit; repos depend both ways (crates do not) |
| C. Move it to GRKit; SRKit drops `gr` | Cleanest split | Breaking change: `SRKit.gr` goes, alpha 4.1 and SRKit's site need GRKit instead |

Recommendation: A now, revisit once GRKit has geodesics [inferred]. No change to SRKit until Tony decides.

## 5. Checks

- An oracle table `oracle/oracle.csv` with its own row IDs (GR-xx), each reproduced by `oracle_check.py`, like SRKit's. First candidates [closed form]: Schwarzschild photon sphere 3M, ISCO 6M, critical impact parameter 3√3 M, the deflection rows in §1, perihelion advance 6πGM/(c²a(1−e²)) in the weak limit, Kerr extremal prograde ISCO M, the Kerr shadow outline at one spin and inclination.
- SRKit's 24 gravity rows stay SRKit's, read through the submodule.
- A cross-check harness at 120 digits, by a different route from the crate (numerical integration of the geodesic equations), like `srkit-gr`'s.
- Invariants: the norm of a four-velocity stays −1 (or 0 for light); E, L, Q are conserved along every geodesic; nothing escapes from inside the horizon.

## 6. Bindings

- Rust crates in a Cargo workspace, `no_std` where possible.
- WebAssembly with a JavaScript wrapper (`GRKit` global), in the same style as `srkit-wasm` and `SRKit`.
- Python through maturin later, if Tony wants it (SRKit's Python binding is already waiting on that call).

## 7. How the demos would use it [inferred throughout]

- **The first-person arena**: a black hole as a set piece. Ships far away stay in the flat arena with the gravity patch; near the hole they move on GRKit geodesics in hole-centred coordinates; the view uses an L3 lookup table. The hard part is the handover: GR has no global inertial frame, so the arena needs a matching zone where both descriptions agree to first order (L5). This needs its own design.
- **SR game** (idle): `srkit-gr` scalars already serve it; geodesics could drive a "visit a black hole" chapter later.
- **The 2D teaching sandbox**: special relativity only. Any general-relativity level would be labelled as such, or live in a separate app.
- **A GRKit demo page** (like the Navigator): fly a camera around a Schwarzschild hole and watch the sky warp. The first public face of GRKit, once Tony says.

## 8. Build order

1. Workspace and CI (fmt, clippy, tests, wasm build), mirroring SRKit's.
2. Oracle table and cross-check harness, empty but running.
3. L1 for Schwarzschild: metric, constants of motion, tetrads.
4. L2 for Schwarzschild light: deflection, capture, the §1 table as oracle rows.
5. L3 for Schwarzschild: camera lookup table, and a private demo page to look at it.
6. L2 for Schwarzschild bodies: bound, plunging and scattering orbits with proper time.
7. Kerr: L1, then null geodesics and the shadow, then timelike geodesics.
8. L5 matching tests against `srkit-gravity` once it is on SRKit `main`.
9. Python binding, if wanted. Decide §4.

## 9. Open questions for Tony

1. Is the name `GRKit` right (unprefixed, like SRKit)?
2. Licence: MIT like SRKit, and when does it go public?
3. `srkit-gr`: option A, B or C (§4)?
4. Closed-form geodesics (elliptic functions, deterministic, more work) or a numerical integrator first (faster to build, steps in time)? The plan assumes closed form.
5. Which spacetimes after Schwarzschild and Kerr, if any: Reissner-Nordström, Schwarzschild-de Sitter, a star's interior?
6. Units in the API: SI like `srkit-gr`, or geometrised (G = c = M = 1) with SI converters?
7. Does the first-person arena get a black hole, and is the matching-zone design worth doing now or later?
8. Depend on SRKit by submodule (set up now) or as a Cargo git dependency?
