# Kerr camera in grkit-render

Date: 17 Dec 2026. Status: settled (built and tested on `claude/kerr-render-2026-12-17`). Details:
`crates/grkit-render/README.md`, section "Kerr camera".

- Started by the coordinator as the Kerr step of the fast-renderer plan, under Tony's "you can start later tasks
  at your discretion" (17 Dec 2026). SIMD and GPU deliberately not started.
- Method: Mino-time closed forms (Carlson `R_F` for the radial time, Jacobi `cn`/`dn` for θ, positive-characteristic
  Legendre `Π` for the polar part of φ, root-subtracted Gauss–Kronrod for the radial part of φ). Chosen over ODE
  integration because cost and error do not grow with ring order and each piece has a reference.
- Camera: ZAMO frame, moving camera through `srkit_core::kinematics::aberrate`. Ring order `⌊κG/2K⌋`;
  `--max-order` caps it (black above), at no change in cost.
- Tested: elliptic functions vs mpmath ≤ 6e-16 (Π(w) 1e-12 for m within 1e-10 of 1); 99 rays vs an mpmath
  quadrature oracle within 4.4e-15 beyond each ray's own conditioning; a = 0 vs `exact::Exact` 2.3e-11 rad on
  9216 rays, captured sets identical; Bardeen shadow edge 1.2e-15 relative on 792 points; `grkit-metric` Mino
  integrator 1.2e-10 rad on 53 rays; boosted shadow edge vs the aberration law 2e-16 rad.
- Measured: 1024² at a = 0.9 in 1.17 s on 4 cores (4.49 s on one, 3.85×), about 4.3 µs per ray per thread.
- Inferred, not tested: f64 pixel rays resolve ring orders to about 11.
- Not modelled: redshift and intensity, light travel time, emitting matter. Drawing only; nothing decides arrival.
