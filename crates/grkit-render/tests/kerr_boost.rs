//! A moving camera: boosting along the line of sight must map the shadow edge by the aberration law
//! `tan(θ'/2) = e^(−φ) tan(θ/2)` (θ from the direction of motion, φ the rapidity) at every azimuth.

use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use grkit_render::kerr::render::KerrCam;

fn edge(cam: &KerrCam, psi: f64) -> f64 {
    let hole = Hole::new(cam.a);
    let st = Station::new(&hole, cam.r, cam.theta);
    let f = 1.0 / libm::tan(cam.fov_deg.to_radians() / 2.0) * (cam.w as f64 / cam.h as f64);
    // image-plane radius → angle from the look direction is atan(ρ/f)
    let esc = |t: f64| {
        let rho = f * libm::tan(t);
        matches!(
            trace(
                &hole,
                &st,
                cam.direction(rho * libm::cos(psi), rho * libm::sin(psi))
            )
            .0,
            Fate::Sky { .. }
        )
    };
    let (mut lo, mut hi) = (1e-6, 1.5);
    for _ in 0..70 {
        let m = 0.5 * (lo + hi);
        if esc(m) {
            hi = m
        } else {
            lo = m
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn boost_along_sight_line_aberrates_shadow_edge() {
    let base = KerrCam {
        a: 0.9,
        r: 30.0,
        theta: 80f64.to_radians(),
        w: 100,
        h: 100,
        fov_deg: 60.0,
        yaw: 0.0,
        pitch: 0.0,
        beta: [0.0; 3],
        ss: 1,
        max_order: 99,
    };
    let mut worst = 0f64;
    for &b in &[-0.5f64, 0.3, -0.9] {
        let moving = KerrCam {
            beta: [-b, 0.0, 0.0],
            ..base
        }; // speed b towards the hole (along the look direction)
        let phi = libm::atanh(b);
        for k in 0..12 {
            let psi = k as f64 * core::f64::consts::PI / 6.0 + 0.1;
            let (t0, t1) = (edge(&base, psi), edge(&moving, psi));
            let want = 2.0 * libm::atan(libm::exp(-phi) * libm::tan(0.5 * t0));
            worst = worst.max((t1 - want).abs());
        }
    }
    println!("worst aberrated-edge difference {worst:e} rad");
    assert!(worst < 1e-12);
}
