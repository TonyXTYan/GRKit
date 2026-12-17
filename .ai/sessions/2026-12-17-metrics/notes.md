# Metrics, 17 Dec 2026

Tony (voice, 17 Dec 2026): "do you want to build the Kerr metric and perhaps a few more? Metrics?" Built alongside the gravitational-lensing work (another session owns Schwarzschild lensing and the SRKit comparison).

- New crate `crates/grkit-metric`, added to the root `Cargo.toml` members, runs under the existing workspace CI (`.github/workflows/ci.yml`).
- Metrics: Kerr–Newman (BL and Kerr–Schild; Kerr at Q = 0), Reissner–Nordström, Kottler, Ellis wormhole. Tested vs inferred: crate README.
- AGENTS.md: one sentence added under Current phase naming this crate.
- Left: Kerr lensing vs SRKit, rendering, closed-form (elliptic) Kerr geodesics, Kerr–Newman shadow test, Kerr deflection series cited but only checked at b = 1000 M.
