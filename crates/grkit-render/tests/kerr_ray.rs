//! Kerr pixel rays against the independent mpmath oracle (`oracle/kerr_ray_oracle.py`, 30 digits): quadrature
//! over `r` for the Mino time and radial azimuth, a Taylor ODE for the polar motion. No elliptic functions there.
//!
//! The oracle starts from the exact (30-digit) constants of the f64 pixel direction; this crate rounds them to
//! f64. Near the shadow edge that rounding is amplified by the ray itself (the Mino time grows like
//! `−ln|b − b_c|`), so each comparison allows the ray's own f64 conditioning, measured by re-tracing the pixel with
//! its direction moved by `10⁻¹⁵`, on top of a fixed `1e-12`.
//!
//! Rays through or within `10⁻⁹` of the spin axis (`|λ| < 10⁻⁹`) gain `π` in azimuth at each axis crossing; the
//! oracle's `u`-ODE cannot see that jump, so for them only the Mino time, `cos θ`, the radial azimuth and that
//! `φ_θ` is a whole multiple of `π` are checked.

use grkit_render::kerr::ray::{trace, Fate, Hole, Station};

#[test]
fn rays_match_mpmath_oracle() {
    let (mut worst, mut n_sky, mut n_cap, mut n_axis, mut worst_cond) = ([0f64; 4], 0, 0, 0, 0f64);
    for line in include_str!("kerr_ray_ref.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let v: Vec<f64> = line.split(' ').map(|t| t.parse().unwrap()).collect();
        let hole = Hole::new(v[0]);
        let st = Station::new(&hole, v[1], v[2]);
        let d = [v[3], v[4], v[5]];
        let (fate, tr) = trace(&hole, &st, d);
        if v[6] == 1.0 {
            assert_eq!(fate, Fate::Captured, "{line}");
            n_cap += 1;
            continue;
        }
        assert!(matches!(fate, Fate::Sky { .. }), "{line}");
        n_sky += 1;
        // the ray's own conditioning
        let e = 1e-15;
        let dp = [d[0] + e * d[1], d[1] - e * d[0] + e * d[2], d[2] - e * d[1]];
        let (_, tp) = trace(&hole, &st, dp);
        let cond = [
            (tp.g - tr.g).abs(),
            (tp.u - tr.u).abs(),
            (tp.phi_r - tr.phi_r).abs(),
            (tp.phi_t - tr.phi_t).abs(),
        ];
        let want = [v[9], v[10], v[11], v[12]];
        let got = [tr.g, tr.u, tr.phi_r, tr.phi_t];
        let axis = tr.lambda.abs() < 1e-9;
        for k in 0..4 {
            if axis && k == 3 {
                let m = tr.phi_t / core::f64::consts::PI;
                assert!(
                    (m - m.round()).abs() < 1e-12,
                    "{line}: φ_θ {} not a multiple of π",
                    tr.phi_t
                );
                continue;
            }
            let scale = if k == 0 { want[0] } else { 1.0 };
            let err = (got[k] - want[k]).abs();
            let excess = (err - 2.0 * cond[k]).max(0.0) / scale;
            worst[k] = worst[k].max(excess);
            worst_cond = worst_cond.max(cond[k] / scale);
            if excess > 1e-12 {
                println!(
                    "{line}\n  component {k}: got {} want {} cond {:e}",
                    got[k], want[k], cond[k]
                );
            }
        }
        if axis {
            n_axis += 1;
        }
    }
    println!(
        "{n_sky} escaping ({n_axis} on or near the axis), {n_cap} captured; worst error beyond the ray's own f64 \
         conditioning: G rel {:e}, cos θ {:e}, φ_r {:e}, φ_θ {:e}; largest conditioning term {worst_cond:e}",
        worst[0], worst[1], worst[2], worst[3]
    );
    assert!(worst.iter().all(|&w| w < 1e-12));
}
