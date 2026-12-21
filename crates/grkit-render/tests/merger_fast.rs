//! The merger renderer's fast path (`Jet4` geodesic equations, per-pixel threads) against the reference path
//! (one `f64` and four `Dual` metric evaluations per call), bit for bit, on small frames in every regime:
//! inspiral, approximate band, the blend into the remnant, and the remnant.

use grkit_methods::sxs::SxsRun;
use grkit_render::fan::Sky;
use grkit_render::merger::*;

#[test]
fn fast_frames_are_bit_identical_to_reference() {
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let r_cam = 40.0;
    let incl = 20f64.to_radians();
    let cam = Camera {
        pos: [0.0, -r_cam * incl.cos(), r_cam * incl.sin()],
        fov_deg: 55.0,
        w: 20,
        h: 12,
    };
    let sky = Sky::new();
    let times = frame_times(&scene, r_cam, 1800.0);
    assert_eq!(times.len(), 238);
    for k in [0, 120, 190, 210, 237] {
        let a = render_reference(&scene, &cam, times[k], &sky, 150.0);
        let b = render(&scene, &cam, times[k], &sky, 150.0);
        for (p, q) in a.rgb.iter().zip(&b.rgb) {
            for c in 0..3 {
                assert_eq!(p[c].to_bits(), q[c].to_bits(), "frame {k}");
            }
        }
        assert_eq!(a.t_min.to_bits(), b.t_min.to_bits());
        assert_eq!(a.steps, b.steps);
        assert_eq!(a.captured, b.captured);
    }
}
