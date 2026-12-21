//! Sky maps for real-time flight (`merger_map`): the normal observer's tetrad, the photon momenta, the map
//! directions, and that the preview's rays stay close to the reference's away from the shadows.
#![allow(clippy::needless_range_loop)]

use grkit_methods::sxs::SxsRun;
use grkit_metric::metric::{Metric, M4};
use grkit_render::merger::{frame_times, Scene, Spacetime};
use grkit_render::merger_map::*;

fn scene() -> (Scene, [f64; 3], Vec<f64>) {
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let incl = 20f64.to_radians();
    let pos = [0.0, -40.0 * incl.cos(), 40.0 * incl.sin()];
    let times = frame_times(&scene, 40.0, 1800.0);
    (scene, pos, times)
}

fn gdot(g: &M4<f64>, a: &[f64; 4], b: &[f64; 4]) -> f64 {
    let mut s = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            s += g[i][j] * a[i] * b[j];
        }
    }
    s
}

#[test]
fn tetrad_is_orthonormal_and_normal_to_the_slice() {
    let (scene, pos, times) = scene();
    let st = Spacetime(&scene);
    // Every regime, and a point near the holes during the band.
    for (t, x) in [
        (times[0], pos),
        (times[180], pos),
        (times[237], pos),
        (times[200], [-2.5, 4.0, -0.8]),
    ] {
        let ev = [t, x[0], x[1], x[2]];
        let g: M4<f64> = st.components(&ev);
        let e = normal_tetrad(&st, &ev);
        for a in 0..4 {
            for b in 0..4 {
                let want = if a != b {
                    0.0
                } else if a == 0 {
                    -1.0
                } else {
                    1.0
                };
                assert!((gdot(&g, &e[a], &e[b]) - want).abs() < 1e-12, "η_{a}{b}");
            }
        }
        // e₀ is the unit normal: its covariant form is −α dt, so g(e₀, ∂_i) = 0 for the spatial coordinate vectors.
        for i in 1..4 {
            let mut d = [0.0; 4];
            d[i] = 1.0;
            assert!(gdot(&g, &e[0], &d).abs() < 1e-12);
        }
        assert!(e[0][0] > 0.0, "future directed");
        // A photon from any direction is null and has unit energy for the observer.
        for d in [[0.6, 0.0, 0.8], [-0.36, 0.48, -0.8], [0.0, -1.0, 0.0]] {
            let p = arriving(&g, &e, d);
            let gi: M4<f64> = st.inverse_components(&ev);
            let mut k = [0.0; 4];
            for a in 0..4 {
                for b in 0..4 {
                    k[a] += gi[a][b] * p[b];
                }
            }
            let null: f64 = (0..4).map(|a| p[a] * k[a]).sum();
            assert!(null.abs() < 1e-12, "null");
            let energy = -gdot(&g, &k, &e[0]);
            assert!((energy - 1.0).abs() < 1e-12, "unit energy");
        }
    }
}

#[test]
fn map_directions_round_trip() {
    for res in [1, 2, 7, 48] {
        for face in 0..6 {
            for j in 0..res {
                for i in 0..res {
                    let d = cube_dir(face, i, j, res);
                    let (f, u, v) = cube_face_uv(d);
                    assert_eq!(f, face);
                    let ui = ((u + 1.0) * 0.5 * res as f64 - 0.5).round() as usize;
                    let vi = ((v + 1.0) * 0.5 * res as f64 - 0.5).round() as usize;
                    assert_eq!((ui, vi), (i, j));
                }
            }
        }
    }
    let q = Inset::towards([0.0, 1.0, -0.4], 20.0, 9);
    let c = q.dir(4, 4);
    let n = (1.0f64 + 0.16).sqrt();
    assert!(
        (c[0]).abs() < 1e-15 && (c[1] - 1.0 / n).abs() < 1e-15 && (c[2] + 0.4 / n).abs() < 1e-15
    );
    // The edge texels' outer edges sit at the half-width.
    let e = q.dir(8, 4);
    let ang = (e[0] * c[0] + e[1] * c[1] + e[2] * c[2]).acos();
    let edge = (q.tan_half * (1.0 - 1.0 / 9.0)).atan();
    assert!((ang - edge).abs() < 1e-12);
}

#[test]
fn preview_rays_follow_the_reference_away_from_the_shadows() {
    let (scene, pos, times) = scene();
    // A small map in the inspiral and one in the merger band.
    for k in [0, 180] {
        let ev = [times[k], pos[0], pos[1], pos[2]];
        let r = sky_map(&scene, ev, 6, 150.0, &Tracing::REFERENCE);
        let p = sky_map(&scene, ev, 6, 150.0, &Tracing::PREVIEW);
        let c = compare_maps(&r.rays, &p.rays);
        assert_eq!(c.fate_differs, 0, "frame {k}");
        assert!(c.angle[0] < 1e-4, "frame {k}: median {:e}", c.angle[0]);
        // Looking straight away from the binary the sky is barely lensed and g is close to 1.
        let away = r
            .rays
            .iter()
            .zip(cube_dirs(6))
            .find(|(_, d)| d[0] * pos[0] + d[1] * pos[1] + d[2] * pos[2] > 0.99 * 40.0);
        if let Some((ray, d)) = away {
            assert_eq!(ray.fate, 2);
            let cos = ray.dir[0] * d[0] + ray.dir[1] * d[1] + ray.dir[2] * d[2];
            assert!(cos > 0.995, "deflection");
            assert!((ray.g - 1.0).abs() < 0.05, "g {}", ray.g);
        }
    }
}
