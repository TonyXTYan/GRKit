//! The batched (SIMD-friendly) radial-φ quadrature against the scalar reference: bit for bit, ray by ray.
use grkit_render::kerr::ell::{RF_Q, RJ_Q, UNIT_R};
use grkit_render::kerr::ray::{trace_with, Fate, Hole, Quad, Station};

#[test]
fn stopping_constants_are_libm_pow() {
    assert_eq!(
        RF_Q.to_bits(),
        libm::pow(3.0 * UNIT_R, -1.0 / 6.0).to_bits()
    );
    assert_eq!(
        RJ_Q.to_bits(),
        libm::pow(0.25 * UNIT_R, -1.0 / 6.0).to_bits()
    );
}

fn bits(f: Fate) -> (u64, u64, u64, i64) {
    match f {
        Fate::Captured => (0, 0, 0, -1),
        Fate::Sky { dir, order } => (
            dir[0].to_bits(),
            dir[1].to_bits(),
            dir[2].to_bits(),
            order as i64,
        ),
    }
}

/// Every ray of a direction grid, for prograde, retrograde, extreme and zero spin, at several camera
/// positions, plus rays bisected onto the shadow edge (high orders, near-double roots).
#[test]
fn batch_quadrature_is_bit_identical_to_scalar() {
    let mut n = 0;
    let mut sky = 0;
    for &a in &[0.0, 0.5, 0.9, 0.998, -0.7] {
        let hole = Hole::new(a);
        for &(r, th) in &[(20.0, 85.0f64), (6.0, 30.0), (3.0, 89.0), (60.0, 5.0)] {
            if r <= hole.rp + 0.1 {
                continue;
            }
            let st = Station::new(&hole, r, th.to_radians());
            let dir = |t: f64, p: f64| {
                [
                    -libm::cos(t),
                    libm::sin(t) * libm::cos(p),
                    libm::sin(t) * libm::sin(p),
                ]
            };
            let check = |d: [f64; 3], n: &mut u32, sky: &mut u32| {
                let (fb, tb) = trace_with(&hole, &st, d, Quad::Batch);
                let (fs, ts) = trace_with(&hole, &st, d, Quad::Scalar);
                assert_eq!(bits(fb), bits(fs), "a={a} r={r} th={th} d={d:?}");
                assert_eq!(
                    tb.phi_r.to_bits(),
                    ts.phi_r.to_bits(),
                    "a={a} r={r} th={th} d={d:?}"
                );
                assert_eq!(tb.evals, ts.evals);
                *n += 1;
                if matches!(fb, Fate::Sky { .. }) {
                    *sky += 1;
                }
            };
            for i in 0..48 {
                for j in 0..24 {
                    let t = std::f64::consts::PI * (i as f64 + 0.5) / 48.0;
                    let p = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / 24.0;
                    check(dir(t, p), &mut n, &mut sky);
                }
            }
            // onto the shadow edge along a few screen azimuths
            for &p in &[0.0, 1.5, 3.0, 4.5] {
                let esc = |t: f64| {
                    matches!(
                        trace_with(&hole, &st, dir(t, p), Quad::Scalar).0,
                        Fate::Sky { .. }
                    )
                };
                let (mut lo, mut hi) = (1e-3, std::f64::consts::PI - 1e-3);
                if esc(lo) || !esc(hi) {
                    continue;
                }
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    if esc(m) {
                        hi = m
                    } else {
                        lo = m
                    }
                }
                for k in [1e-1, 1e-3, 1e-6, 1e-9, 1e-12, 1e-14] {
                    check(dir(hi + k, p), &mut n, &mut sky);
                    check(dir(lo - k, p), &mut n, &mut sky);
                }
            }
        }
    }
    assert!(n > 20_000 && sky > 5_000, "{n} rays, {sky} to the sky");
}
