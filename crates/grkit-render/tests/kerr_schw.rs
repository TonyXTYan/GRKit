//! The Kerr camera at `a = 0` against the Schwarzschild closed form already in this crate (`exact::Exact`,
//! GRKit's Schwarzschild crate underneath): the same static eye, the same pixel directions, the far direction of
//! every ray and which rays are captured.

use grkit_render::exact::Exact;
use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use grkit_render::kerr::render::KerrCam;
use grkit_render::optics::{Index, Model};

fn ang(a: [f64; 3], b: [f64; 3]) -> f64 {
    // atan2(|a × b|, a·b): accurate for small angles
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    libm::atan2(
        (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt(),
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
    )
}

#[test]
fn a_zero_matches_schwarzschild_closed_form() {
    let mut worst = 0f64;
    let mut n = [0usize; 2];
    for &(r, th_deg, fov) in &[
        (6.0f64, 90.0, 120.0),
        (20.0, 37.0, 60.0),
        (200.0, 120.0, 8.0),
    ] {
        let rho = 0.5 * ((r - 1.0) + (r * r - 2.0 * r).sqrt());
        let ex = Exact::new(Index::new(Model::Gr, 1.0), rho, 0.5);
        let cam = KerrCam {
            a: 0.0,
            r,
            theta: f64::to_radians(th_deg),
            w: 64,
            h: 48,
            fov_deg: fov,
            yaw: 0.0,
            pitch: 0.0,
            beta: [0.0; 3],
            ss: 1,
            max_order: 99,
        };
        let hole = Hole::new(0.0);
        let st = Station::new(&hole, r, cam.theta);
        let (s, u) = (st.s, st.u);
        let er = [s, 0.0, u];
        let et = [u, 0.0, -s];
        let ep = [0.0, 1.0, 0.0];
        for py in 0..cam.h {
            for px in 0..cam.w {
                let uu =
                    ((2.0 * (px as f64 + 0.5)) / cam.w as f64 - 1.0) * cam.w as f64 / cam.h as f64;
                let vv = 1.0 - 2.0 * (py as f64 + 0.5) / cam.h as f64;
                let d = cam.direction(uu, vv);
                let view = libm::acos((-d[0]).clamp(-1.0, 1.0));
                let (fate, _) = trace(&hole, &st, d);
                let want = ex.far_dir(view);
                match (fate, want) {
                    (Fate::Captured, None) => n[1] += 1,
                    (Fate::Sky { dir, .. }, Some(f)) => {
                        n[0] += 1;
                        let tn = (d[1] * d[1] + d[2] * d[2]).sqrt();
                        let t = [0.0, d[1] / tn, d[2] / tn];
                        let tw: [f64; 3] = core::array::from_fn(|i| t[1] * et[i] + t[2] * ep[i]);
                        let fw: [f64; 3] = core::array::from_fn(|i| -f[0] * er[i] + f[1] * tw[i]);
                        let e = ang(dir, fw);
                        worst = worst.max(e);
                    }
                    (got, want) => panic!("r {r} view {view}: kerr {got:?} vs exact {want:?}"),
                }
            }
        }
    }
    println!(
        "a = 0: {} sky rays, {} captured; worst far-direction difference {worst:e} rad",
        n[0], n[1]
    );
    assert!(worst < 1e-9);
}
