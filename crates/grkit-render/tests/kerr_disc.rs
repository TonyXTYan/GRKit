//! The disc's equatorial crossings (`kerr::disc::Path`) against GRKit's independent Kerr integrator
//! (`grkit-metric`: Dormand–Prince on the second-order Mino-time equations), and the redshift seen face-on
//! against the Bardeen–Press–Teukolsky closed form.

use grkit_metric::kerr_newman::{Constants, KerrNewman};
use grkit_metric::ode::Options;
use grkit_render::kerr::disc::Path;
use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use grkit_render::shift::{keplerian, Camera, Frame, KerrPoint, Stationary};

fn rng(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}

const OPTS: Options = Options {
    rtol: 1e-13,
    atol: 1e-15,
    h0: 1e-6,
    h_max: 0.05,
    max_steps: 2_000_000,
};

/// First equatorial crossing of the back ray by the integrator: `(Mino time, r)`, or `None` if it escapes past
/// `r = 1e4` or reaches the horizon first.
fn integrator_crossing(
    a: f64,
    ro: f64,
    th: f64,
    d: [f64; 3],
    lam: f64,
    eta: f64,
) -> Option<(f64, f64)> {
    let kn = KerrNewman::kerr(1.0, a);
    let c = Constants {
        e: 1.0,
        l: lam,
        carter: eta,
        mu2: 0.0,
    };
    let rr = kn.radial_potential(ro, &c).max(0.0).sqrt();
    let tt = kn.polar_potential(th, &c).max(0.0).sqrt();
    let y0 = [0.0, ro, th, 0.0, d[0].signum() * rr, d[1].signum() * tt];
    let side = libm::cos(th).signum();
    let rp = 1.0 + (1.0 - a * a).sqrt();
    let mut prev = (0.0, y0);
    let mut last = (0.0, y0);
    let out = kn.integrate_mino(
        y0,
        &c,
        1e3,
        OPTS,
        |y| {
            if libm::cos(y[2]) * side < 0.0 {
                Some(1)
            } else if y[1] > 1e4 || y[1] < rp + 1e-6 {
                Some(2)
            } else {
                None
            }
        },
        |l, y| {
            prev = last;
            last = (l, *y);
        },
    );
    if out.y[1] > 1e4 || out.y[1] < rp + 1e-6 || libm::cos(out.y[2]) * side >= 0.0 {
        return None;
    }
    // the crossing lies in the last step, after `prev`; bisect on the step length from `prev`
    let (l0, yp) = if last.0 == out.lambda { prev } else { last };
    let (mut lo, mut hi) = (0.0, out.lambda - l0);
    let mut r_at = 0.0;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let o = kn.integrate_mino(yp, &c, mid, OPTS, |_| None, |_, _| {});
        r_at = o.y[1];
        if libm::cos(o.y[2]) * side < 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo < 1e-15 * (l0 + hi).abs().max(1e-12) {
            break;
        }
    }
    Some((l0 + 0.5 * (lo + hi), r_at))
}

#[test]
fn crossings_match_grkit_metric_integrator() {
    let mut seed = 11u64;
    let (mut n, mut n_capt, mut worst_r, mut worst_t) = (0, 0, 0f64, 0f64);
    for &a in &[0.0f64, 0.5, 0.95] {
        for &ro in &[8.0f64, 20.0, 60.0] {
            let mut tries = 0;
            let mut got = 0;
            while got < 7 && tries < 400 {
                tries += 1;
                let th = 0.2 + 2.7 * rng(&mut seed);
                // aim roughly at the hole so most rays cross the plane near it
                let v = [
                    -1.0,
                    0.6 * (rng(&mut seed) - 0.5),
                    0.6 * (rng(&mut seed) - 0.5),
                ];
                let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                let d = [v[0] / nv, v[1] / nv, v[2] / nv];
                let hole = Hole::new(a);
                let st = Station::new(&hole, ro, th);
                let Some(p) = Path::new(&hole, &st, d) else {
                    continue;
                };
                let Some(tau) = p.crossing(0) else {
                    continue;
                };
                let r = p.r_at(tau);
                if r < 1.05 * hole.rp {
                    continue; // too close to the horizon for the integrator's tolerance to mean much
                }
                let Some((ti, ri)) = integrator_crossing(a, ro, st_theta(&st), d, p.lambda, p.eta)
                else {
                    continue;
                };
                // u at the closed-form crossing time is zero
                assert!(p.u_at(tau).abs() < 1e-12, "u at crossing {}", p.u_at(tau));
                worst_r = worst_r.max((r - ri).abs() / ri);
                worst_t = worst_t.max((tau - ti).abs() / ti);
                if !p.escapes {
                    n_capt += 1;
                }
                n += 1;
                got += 1;
            }
        }
    }
    println!(
        "{n} rays ({n_capt} captured): worst crossing radius {worst_r:e}, worst Mino time {worst_t:e} (relative)"
    );
    assert!(n >= 50 && n_capt >= 5, "n {n} captured {n_capt}");
    assert!(worst_r < 1e-9 && worst_t < 1e-9);
}

fn st_theta(st: &Station) -> f64 {
    libm::atan2(st.s, st.u)
}

#[test]
fn polar_motion_matches_trace_at_infinity() {
    // the disc path's copy of the polar solution gives trace's final cos θ
    let mut seed = 5u64;
    let mut n = 0;
    let mut worst = 0f64;
    for &a in &[0.3f64, 0.9, 0.998] {
        for _ in 0..200 {
            let th = 0.1 + 2.9 * rng(&mut seed);
            let v = [
                rng(&mut seed) - 0.5,
                rng(&mut seed) - 0.5,
                rng(&mut seed) - 0.5,
            ];
            let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let d = [v[0] / nv, v[1] / nv, v[2] / nv];
            let hole = Hole::new(a);
            let st = Station::new(&hole, 15.0, th);
            let (fate, tr) = trace(&hole, &st, d);
            let Fate::Sky { .. } = fate else { continue };
            let Some(p) = Path::new(&hole, &st, d) else {
                continue;
            };
            if !p.u_at(0.0).is_finite() {
                continue; // vortical
            }
            assert!(p.escapes && (p.total - tr.g).abs() <= 1e-15 * tr.g);
            worst = worst.max((p.u_at(p.total) - tr.u).abs());
            n += 1;
        }
    }
    println!("{n} rays: worst |Δ cos θ| at infinity {worst:e}");
    assert!(n > 300 && worst < 1e-14);
}

#[test]
fn face_on_disc_redshift() {
    // A distant camera on the spin axis: every photon reaching it has L = 0, so a ring at r is seen at
    // g = (1/uᵗ(r)) / α_o, with uᵗ the circular orbit's (here from grkit-metric's metric-only route) and
    // α_o = √(Δ/(r_o² + a²)) the camera's lapse on the axis. At a = 0 this is the classic √(1 − 3/r)/√(1 − 2/r_o).
    use grkit_metric::circular::norm_n;
    let mut worst = 0f64;
    let mut n = 0;
    for &a in &[0.0f64, 0.6, 0.998] {
        let kn = KerrNewman::kerr(1.0, a);
        let ro: f64 = 1e6;
        let hole = Hole::new(a);
        let st = Station::new(&hole, ro, 0.0);
        let cam = Camera::new(KerrPoint::new(a, ro, 1e-9), Frame::Zamo, [0.0; 3]).unwrap();
        let alpha_o = ((ro * ro - 2.0 * ro + a * a) / (ro * ro + a * a)).sqrt();
        for k in 1..=40 {
            // impact parameters 3 … 30 M seen from 1e6 M
            let b = 3.0 + 27.0 * k as f64 / 40.0;
            let e = b / ro;
            let d = [-(1.0 - e * e).sqrt(), e, 0.0];
            let Some(p) = Path::new(&hole, &st, d) else {
                continue;
            };
            let Some((_, r)) = p.disc_hit(grkit_render::shift::isco(a), 1e3, 0) else {
                continue;
            };
            let px = cam.pixel(d);
            let g = cam.g(&px, p.lambda, &keplerian(a, r).unwrap());
            let ut = 1.0 / (-norm_n(&kn, r, true)).sqrt();
            let want = 1.0 / ut / alpha_o;
            if a == 0.0 {
                let classic = (1.0 - 3.0 / r).sqrt() / (1.0 - 2.0 / ro).sqrt();
                assert!((classic - want).abs() < 1e-14);
            }
            worst = worst.max((g - want).abs() / want);
            assert!(p.lambda.abs() < 1e-6, "λ {}", p.lambda);
            n += 1;
        }
    }
    println!("{n} rings: worst |g − 1/(uᵗ α_o)| relative {worst:e}");
    assert!(n > 100 && worst < 1e-9);
}

#[test]
fn keplerian_matches_grkit_metric_circular_orbits() {
    use grkit_metric::circular::{energy_momentum, norm_n, omega};
    let mut worst = 0f64;
    for &a in &[0.0f64, 0.3, 0.9, 0.998] {
        let kn = KerrNewman::kerr(1.0, a);
        let r0 = grkit_render::shift::isco(a);
        assert!((r0 - kn.isco_kerr(true)).abs() < 1e-14 * r0);
        for k in 0..30 {
            let r = r0 * (1.0 + 0.3 * k as f64);
            let em = keplerian(a, r).unwrap();
            let w: f64 = omega(&kn, r, true);
            let ut = 1.0 / (-norm_n(&kn, r, true)).sqrt();
            worst = worst.max((em.omega - w).abs() / w);
            worst = worst.max((em.ut - ut).abs() / ut);
            // the same orbit through the ZAMO form (uᵗ)⁻² = α² − ϖ²(Ω − ω)²
            let st = Stationary::at(
                &KerrPoint::new(a, r, core::f64::consts::FRAC_PI_2),
                em.omega,
            )
            .unwrap();
            worst = worst.max((st.ut - em.ut).abs() / em.ut);
            // grkit-metric's metric-only energy against its BPT closed form (used by the flux test)
            let (e, _l) = energy_momentum(&kn, r, true);
            worst = worst.max((e - kn.circular_energy_kerr(r, true)).abs() / e);
        }
    }
    println!("worst relative difference {worst:e}");
    assert!(worst < 1e-12);
}

/// Rays for which Newton's steps in `r_at` bounce between two points for all 200 of them: six in 59 million random
/// crossings, and all six came back wrong, by 4e-5 to 46% of the radius. The expected radii are the Mino-time
/// integral `∫ dr/√R` inverted by mpmath at 40 digits, for the `λ`, `η` and time that the path holds.
#[test]
fn crossings_are_right_where_newton_bounces() {
    // spin, camera radius and angle, look direction, crossing number, radius
    let rays = [
        (
            0.999999,
            42.81904214444437,
            2.3187002322787333,
            [
                -0.995595857718459,
                -0.08899668633245385,
                -0.029469949366919594,
            ],
            1,
            1.9874269912680213,
        ),
        (
            0.999999,
            42.87047159271748,
            1.0092267963002113,
            [
                -0.9955825688184657,
                0.09075274827798589,
                -0.02406838891196722,
            ],
            1,
            2.0461744989915713,
        ),
        (
            0.998,
            40.7882449604674,
            1.0191917926258565,
            [
                -0.9950516575211253,
                0.09651336296452444,
                -0.02360867708574617,
            ],
            1,
            2.0609954802015676,
        ),
        (
            0.95,
            61.860511040147244,
            1.6402872840329323,
            [
                -0.9973797709727195,
                0.07225906648845293,
                -0.003495677991929498,
            ],
            0,
            2.5211179363006282,
        ),
        (
            0.999999,
            22.71656356423564,
            1.5375686963287034,
            [
                -0.9888972163789953,
                -0.13198699979870684,
                -0.06827684323407485,
            ],
            0,
            1.8982136066945763,
        ),
        (
            0.95,
            57.19274425446485,
            1.339622753145288,
            [
                -0.9976759525516761,
                -0.06393349259883674,
                -0.02356272955793079,
            ],
            0,
            2.2602648758052567,
        ),
    ];
    for (a, ro, th, d, k, expected) in rays {
        let hole = Hole::new(a);
        let st = Station::new(&hole, ro, th);
        let p = Path::new(&hole, &st, d).unwrap();
        let r = p.r_at(p.crossing(k).unwrap());
        assert!(
            (r / expected - 1.0).abs() < 1e-14,
            "a {a} ro {ro}: {r} for {expected}"
        );
    }
}
