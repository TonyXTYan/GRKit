//! The shadow edge of the Kerr camera against the analytic critical curve (Bardeen 1973): every spherical photon
//! orbit `r_s ∈ [r_pro, r_retro]` gives `(λ, η)` (here from GRKit's independent `grkit-metric` Kerr–Newman code),
//! hence the exact viewing direction of the edge for a ZAMO at finite `(r_o, θ_o)`. Along the great circle from
//! the hole's centre direction through that point, the traced rays must switch from captured to escaping there.

use grkit_metric::kerr_newman::KerrNewman;
use grkit_render::kerr::ray::{trace, Fate, Hole, Station};

#[test]
fn shadow_edge_is_bardeen_curve() {
    let mut worst = 0f64;
    let mut count = 0;
    for &a in &[0.5f64, 0.9, 0.998] {
        let kn = KerrNewman::kerr(1.0, a);
        let (rpro, rret) = (kn.photon_orbit_kerr(true), kn.photon_orbit_kerr(false));
        for &(ro, th_deg) in &[
            (15.0f64, 90.0f64),
            (50.0, 60.0),
            (8.0, 17.0),
            (1000.0, 85.0),
        ] {
            let hole = Hole::new(a);
            let th = th_deg.to_radians();
            let st = Station::new(&hole, ro, th);
            // ZAMO quantities, written out again here from the metric
            let (s, u) = (libm::sin(th), libm::cos(th));
            let sig = ro * ro + a * a * u * u;
            let del = ro * ro - 2.0 * ro + a * a;
            let big = (ro * ro + a * a) * (ro * ro + a * a) - a * a * del * s * s;
            let (alpha, omega, varpi) = (
                (sig * del / big).sqrt(),
                2.0 * a * ro / big,
                (big / sig).sqrt() * s,
            );
            for i in 0..=40 {
                let rs = rpro + (rret - rpro) * (i as f64 + 0.5) / 41.0;
                let (lam, eta) = kn.spherical_photon_constants(rs);
                let th2 = eta + a * a * u * u - lam * lam * u * u / (s * s);
                if th2 < 0.0 {
                    continue; // this orbit is not seen from this inclination
                }
                let rr = ro.powi(4)
                    + (a * a - eta - lam * lam) * ro * ro
                    + 2.0 * (eta + (lam - a) * (lam - a)) * ro
                    - a * a * eta;
                for sgn in [1.0, -1.0] {
                    // photon momentum (E = 1) in the ZAMO frame, arriving outward
                    let el = (1.0 - omega * lam) / alpha;
                    let n = [
                        rr.sqrt() / (sig * del).sqrt() / el,
                        sgn * th2.sqrt() / sig.sqrt() / el,
                        lam / varpi / el,
                    ];
                    let dc = [-n[0], -n[1], -n[2]];
                    let tc = libm::atan2((dc[1] * dc[1] + dc[2] * dc[2]).sqrt(), -dc[0]);
                    let tn = (dc[1] * dc[1] + dc[2] * dc[2]).sqrt();
                    let e = [0.0, dc[1] / tn, dc[2] / tn];
                    let dir = |t: f64| [-libm::cos(t), libm::sin(t) * e[1], libm::sin(t) * e[2]];
                    let esc = |t: f64| matches!(trace(&hole, &st, dir(t)).0, Fate::Sky { .. });
                    let (mut lo, mut hi) = (tc * (1.0 - 0.02), tc * (1.0 + 0.02));
                    assert!(
                        !esc(lo) && esc(hi),
                        "a {a} r {ro} th {th_deg} rs {rs}: no edge near {tc}"
                    );
                    for _ in 0..60 {
                        let mid = 0.5 * (lo + hi);
                        if esc(mid) {
                            hi = mid
                        } else {
                            lo = mid
                        }
                    }
                    worst = worst.max((0.5 * (lo + hi) - tc).abs() / tc);
                    count += 1;
                }
            }
        }
    }
    println!("{count} edge points; worst relative offset of the traced edge from Bardeen's curve {worst:e}");
    assert!(worst < 1e-10);
}
