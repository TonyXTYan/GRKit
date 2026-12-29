//! `name arg arg ...` on each input line, the kit's result on each output line. Numbers are written so that they
//! read back to the same bits. Balls are written `mid_hex exp2 radius_hex exp2`, exactly.
//! No physics is computed here: every line is one call of a public GRKit function, or a few. `oracle/cas` and `lean/bridge` use it.

mod algorithms;
mod bridges;
mod exotic;
mod generator;
mod more;
mod warp;
mod waves;

use grkit_match as gm;
use grkit_methods::{binary, lens, pn};
use grkit_metric::conventions::{Conventions, Object};
use grkit_metric::measured::MeasuredHole;
use grkit_metric::metric::{christoffel, kretschmann, ricci, riemann, Metric};
use grkit_metric::ode::Options;
use grkit_metric::{circular, geodesic, kerr_schild, spherical};
use grkit_metric::{Constants, EllisWormhole, KerrNewman, KerrSchild, Kottler, ReissnerNordstrom};
use grkit_prec::cells::{CellPos, Fixed};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::mag::Mag;
use grkit_prec::problems::{kerr_constraints, kerr_initial, kerr_rk4, Arrival, KerrOrbit};
use grkit_prec::{decide, ell as pell, Ball, Dd, Iv, Scalar};
use grkit_render::kerr::cx::C64;
use grkit_render::kerr::disc::Path;
use grkit_render::kerr::ell::{self as rell, Jac};
use grkit_render::kerr::quad;
use grkit_render::kerr::ray::{trace, trace_with, Fate, Hole, Quad, Station};
use grkit_render::kerr::roots::{roots, Roots};
use grkit_render::shift;
use grkit_schwarzschild::Schwarzschild;
use srkit_core::uncertain::Uncertain;
use std::io::{BufRead, Write};

type Out = Vec<String>;

fn f(v: &[f64]) -> Out {
    v.iter().map(|x| format!("{x:?}")).collect()
}

fn mag(m: &Mag) -> String {
    format!("{:x} {}", m.m, m.e)
}

fn ball<const W: usize>(b: &Ball<W>) -> String {
    if b.nan {
        return "nan 0 0 0".into();
    }
    let d = b.m.digits();
    let hex: String = d.iter().rev().map(|x| format!("{x:016x}")).collect();
    format!(
        "{}{} {} {}",
        if b.neg { "-" } else { "+" },
        hex,
        b.e,
        mag(&b.r)
    )
}

/// A ball of midpoint `x` and radius `r`, both exact.
fn mk<const W: usize>(x: f64, r: f64) -> Ball<W> {
    Ball::<W>::from_f64(x).inflate_mag(&Mag::from_f64_up(r))
}

fn balls<const W: usize>(op: &str, a: &[f64]) -> Out {
    let b = |i: usize| Ball::<W>::from_f64(a[i]);
    let one = |v: Ball<W>| vec![ball(&v)];
    match op {
        "ln" => one(mk::<W>(a[0], a[1]).ln_b()),
        "exp" => one(mk::<W>(a[0], a[1]).exp_b()),
        "sincos" => {
            let (s, c) = mk::<W>(a[0], a[1]).sin_cos_b();
            vec![ball(&s), ball(&c)]
        }
        "atan" => one(mk::<W>(a[0], a[1]).atan_b()),
        "sqrt0" => one(mk::<W>(a[0], a[1]).sqrt0_b()),
        "hull" => one(mk::<W>(a[0], a[1]).hull_b(&mk::<W>(a[2], a[3]))),
        "third" => {
            // 1/3 at 512 bits, narrowed: `widen` with digits to drop
            let t = Ball::<16>::from_f64(a[0]).div_b(&Ball::from_f64(a[1]));
            one(t.widen::<W>())
        }
        "midf64" => {
            let t = b(0).div_b(&b(1));
            vec![
                ball(&t),
                format!("{:?}", t.mid_f64()),
                format!("{:?}", t.rel_bits()),
            ]
        }
        "sign" => {
            let t = mk::<W>(a[0], a[1]);
            vec![format!("{}", t.is_pos()), format!("{:?}", t.round_mid())]
        }
        "pi" => one(Ball::<W>::pi_b()),
        "ln2" => one(Ball::<W>::ln2()),
        "rf" => one(pell::rf(&b(0), &b(1), &b(2))),
        "rj" => one(pell::rj(&b(0), &b(1), &b(2), &b(3))),
        "rd" => one(pell::rd(&b(0), &b(1), &b(2))),
        "rc" => one(pell::rc(&b(0), &b(1))),
        "ell" => {
            // m, u, n: K, E, sn(u), and at the reduced point p: F, E, Π(n), plus Π(n | m)
            let e = pell::Ell::new(&b(0));
            let (j, p, d) = e.reduce(&b(1));
            let at = e.at(&p);
            vec![
                ball(&e.k),
                ball(&e.ec),
                ball(&e.sn(&b(1))),
                format!("{j}"),
                ball(&p),
                ball(&d),
                ball(&at.f),
                ball(&e.e_inc(&at)),
                ball(&e.pi_inc(&at, &b(2))),
                ball(&e.pi_c(&b(2))),
            ]
        }
        "ellq" => {
            // m: K, E, the nome
            let e = pell::Ell::new(&b(0));
            vec![ball(&e.k), ball(&e.ec), ball(&e.q)]
        }
        "kerr_cf" => {
            let o = KerrOrbit {
                a: a[0],
                e: a[1],
                l: a[2],
                q: a[3],
                r0: 0.0,
            };
            let k = KerrCf::<Ball<W>>::new(&o);
            let mut v: Out = k.roots.iter().map(ball).collect();
            v.push(ball(&k.radial_period()));
            v.push(ball(&k.polar_period()));
            v.push(ball(&k.mean_dt_dlambda()));
            for x in k.at(&b(4)).iter() {
                v.push(ball(x));
            }
            v
        }
        _ => vec!["unknown".into()],
    }
}

fn metric_all<M: Metric>(m: &M, x: &[f64; 4], what: &str) -> Out {
    match what {
        "g" => f(&m.components::<f64>(x).concat()),
        "gamma" => f(&christoffel::<M, f64>(m, x).concat().concat()),
        "riemann" => f(&riemann(m, x).concat().concat().concat()),
        "ricci" => f(&ricci(m, x).concat()),
        "kretschmann" => f(&[kretschmann(m, x)]),
        "jet" => {
            let (g, dg) = grkit_metric::metric::metric_jet(m, x);
            let mut v = g.concat();
            v.extend(dg.concat().concat());
            f(&v)
        }
        _ => vec!["unknown".into()],
    }
}

/// `kind what p1 p2 p3 x0 x1 x2 x3`
fn metric(kind: &str, what: &str, a: &[f64]) -> Out {
    let x = [a[3], a[4], a[5], a[6]];
    match kind {
        "kn" => metric_all(&KerrNewman::new(a[0], a[1], a[2]), &x, what),
        "ks" => metric_all(&KerrSchild::new(a[0], a[1], a[2]), &x, what),
        "rn" => metric_all(&ReissnerNordstrom::new(a[0], a[1]), &x, what),
        "kottler" => metric_all(&Kottler::new(a[0], a[1]), &x, what),
        "ellis" => metric_all(&EllisWormhole::new(a[0]), &x, what),
        "kruskal" => metric_all(&grkit_bridges::Kruskal::new(a[0]), &x, what),
        _ => vec!["unknown".into()],
    }
}

const OPTS: Options = Options {
    rtol: 1e-13,
    atol: 1e-15,
    h0: 1e-3,
    h_max: f64::INFINITY,
    max_steps: 2_000_000,
};

fn hole(a: &[f64]) -> binary::Hole {
    binary::Hole {
        m: a[0],
        a: a[1],
        path: binary::Worldline::Inertial {
            z0: [a[2], a[3], a[4]],
            v: [a[5], a[6], a[7]],
        },
    }
}

fn call(name: &str, w: &[&str]) -> Out {
    let a: Vec<f64> = w.iter().filter_map(|s| s.parse().ok()).collect();
    let i = |k: usize| w[k].parse::<i128>().expect("integer");
    match name {
        // grkit-num
        "num.rf" => f(&[grkit_num::carlson_rf(a[0], a[1], a[2])]),
        "num.k" => f(&[grkit_num::legendre_k(a[0])]),
        "num.f" => f(&[grkit_num::legendre_f(a[0], a[1])]),
        // grkit-render: elliptic functions, quartic, rays, disc
        "ell.rf" => f(&[rell::rf(a[0], a[1], a[2])]),
        "ell.rfc" => {
            let z = rell::rf_c(
                C64::new(a[0], a[1]),
                C64::new(a[2], a[3]),
                C64::new(a[4], a[5]),
            );
            f(&[z.re, z.im])
        }
        "ell.rc1" => f(&[rell::rc1(a[0])]),
        "ell.rj" => f(&[rell::rj(a[0], a[1], a[2], a[3])]),
        "ell.jac" => {
            // m, mc, u, phi, n, nc
            let j = Jac::new(a[0], a[1]);
            let (s, c, d) = j.sncndn(a[2]);
            let pic = j.pi_c(a[4], a[5]);
            f(&[j.k, s, c, d, j.f(a[3]), pic, j.pi_w(a[4], a[5], a[2], pic)])
        }
        "ellq" => {
            // the f64 version of the wide code
            let e = pell::Ell::<f64>::new(&a[0]);
            f(&[e.k, e.ec, e.q])
        }
        "num.root" => {
            // which function, its parameter, lo, hi -> the root and the evaluations
            let (k, p, mut n) = (a[0] as i32, a[1], 0);
            let r = grkit_num::root(
                |x| {
                    n += 1;
                    match k {
                        0 => x.powi(3) - p,
                        1 => x.exp() - p,
                        2 => p - x.ln(),
                        3 => (x - p).atan(),
                        4 => (x - p).powi(9),
                        5 => 1.0 / x - p,
                        6 => (x - p).sqrt() - 0.1,
                        7 => (x - p).signum(),
                        _ => (x - p).tanh() + 1e-3 * (x - p),
                    }
                },
                a[2],
                a[3],
            );
            f(&[r, n as f64])
        }
        "gauss_table" => {
            // Observe both signed nodes in evaluation order. Integrating
            // a function that selects just one node recovers its weight.
            let mut nodes = Vec::new();
            quad::gauss(
                |x| {
                    nodes.push(x);
                    0.0
                },
                -1.0,
                1.0,
            );
            let mut values = Vec::new();
            for &z in &nodes {
                let weight = quad::gauss(|x| if x == z { 1.0 } else { 0.0 }, -1.0, 1.0);
                let batched = quad::gauss_batch(
                    |x, y| {
                        assert_eq!(x.as_slice(), nodes.as_slice());
                        for (v, &t) in y.iter_mut().zip(x) {
                            *v = if t == z { 1.0 } else { 0.0 };
                        }
                    },
                    -1.0,
                    1.0,
                );
                assert_eq!(weight.to_bits(), batched.to_bits());
                values.extend([z, weight]);
            }
            f(&values)
        }
        "gauss" => {
            // power, a, b: ∫ x^power; then with a pole: re, im, a, b: ∫ dx/((x − re)² + im²)
            if a.len() == 3 {
                f(&[quad::gauss(|x| x.powi(a[0] as i32), a[1], a[2])])
            } else {
                f(&[
                    quad::gauss(|x| 1.0 / ((x - a[0]).powi(2) + a[1] * a[1]), a[2], a[3]),
                    quad::reach(C64::new(a[0], a[1])),
                ])
            }
        }
        "roots" => match roots(a[0], a[1], a[2]) {
            Roots::Four(r) => f(&[4.0, r[0], 0.0, r[1], 0.0, r[2], 0.0, r[3], 0.0]),
            Roots::Two(r, z) => f(&[2.0, r[0], 0.0, r[1], 0.0, z.re, z.im, z.re, -z.im]),
            Roots::None(z, y) => f(&[0.0, z.re, z.im, z.re, -z.im, y.re, y.im, y.re, -y.im]),
        },
        "station" => {
            let s = Station::new(&Hole::new(a[0]), a[1], a[2]);
            f(&[s.alpha(), s.omega(), s.varpi(), s.sig()])
        }
        "trace" => {
            let h = Hole::new(a[0]);
            let (fate, t) = trace(&h, &Station::new(&h, a[1], a[2]), [a[3], a[4], a[5]]);
            let (esc, d, n) = match fate {
                Fate::Captured => (0.0, [0.0; 3], 0),
                Fate::Sky { dir, order } => (1.0, dir, order),
            };
            f(&[
                esc, t.lambda, t.eta, t.g, t.u, t.phi_r, t.phi_t, d[0], d[1], d[2], n as f64,
            ])
        }
        "disc" => {
            let h = Hole::new(a[0]);
            match Path::new(&h, &Station::new(&h, a[1], a[2]), [a[3], a[4], a[5]]) {
                None => vec!["none".into()],
                Some(p) => {
                    let mut v = vec![p.total, if p.escapes { 1.0 } else { 0.0 }];
                    for n in 0..3 {
                        if let Some(t) = p.crossing(n) {
                            v.extend([t, p.r_at(t), p.u_at(t)]);
                        }
                    }
                    let t = 0.37 * p.total;
                    v.extend([t, p.r_at(t), p.u_at(t)]);
                    f(&v)
                }
            }
        }
        "edge" => {
            // as "trace", then the same with every panel in four, and radii along the path
            let h = Hole::new(a[0]);
            let (st, d) = (Station::new(&h, a[1], a[2]), [a[3], a[4], a[5]]);
            let (fate, t) = trace(&h, &st, d);
            let (_, u) = trace_with(&h, &st, d, Quad::Fine);
            let esc = !matches!(fate, Fate::Captured);
            let mut v = vec![
                f64::from(u8::from(esc)),
                t.lambda,
                t.eta,
                t.g,
                t.phi_r,
                u.phi_r,
                t.evals as f64,
            ];
            if let Some(p) = Path::new(&h, &st, d) {
                v.push(p.total);
                for q in &a[6..] {
                    v.push(p.r_at(q * p.total));
                }
            }
            f(&v)
        }
        "page_thorne" => f(&[shift::page_thorne(a[0], a[1]), shift::isco(a[0])]),
        "disc_t" => {
            let d = shift::Disc::new(a[0], a[1], a[2], a[3]);
            f(&[d.temperature(a[4]), d.r_in])
        }
        "camera" => {
            // a, r, theta, static?, beta(3), d(3), r_emit
            let p = shift::KerrPoint::new(a[0], a[1], a[2]);
            let fr = if a[3] > 0.0 {
                shift::Frame::Static
            } else {
                shift::Frame::Zamo
            };
            match shift::Camera::new(p, fr, [a[4], a[5], a[6]]) {
                None => vec!["none".into()],
                Some(c) => {
                    let px = c.pixel([a[7], a[8], a[9]]);
                    // λ of the photon that arrives along −d_zamo
                    let e = p.alpha - p.omega * p.varpi * px.d_zamo[2];
                    let lam = -p.varpi * px.d_zamo[2] / e;
                    let em = shift::keplerian(a[0], a[10]).expect("orbit");
                    f(&[
                        px.d_zamo[0],
                        px.d_zamo[1],
                        px.d_zamo[2],
                        px.doppler,
                        c.g(&px, lam, &em),
                        lam,
                    ])
                }
            }
        }
        // grkit-exotic
        n if n.starts_with("exotic.") => f(&exotic::call(&n[7..], &a)),
        // grkit-web, the energy generator
        n if n.starts_with("generator.") => f(&generator::call(&n[10..], &a)),
        // grkit-waves
        n if n.starts_with("waves.") => f(&waves::call(&n[6..], &a)),
        // grkit-warp
        n if n.starts_with("warp.") => f(&warp::call(&n[5..], &a)),
        // grkit-metric
        "metric" => metric(w[0], w[1], &a),
        n if n.starts_with("bridge.") => f(&bridges::call(&n[7..], w[0], &a)),
        "bl_to_ks" => {
            let (x, j) = kerr_schild::bl_to_ks(
                &KerrNewman::new(a[0], a[1], a[2]),
                &[a[3], a[4], a[5], a[6]],
            );
            let mut v = x.to_vec();
            v.extend(j.concat());
            f(&v)
        }
        "ks_lz" => f(&[KerrSchild::lz(
            &[a[0], a[1], a[2], a[3]],
            &[a[4], a[5], a[6], a[7]],
        )]),
        "rn_series" => f(&[ReissnerNordstrom::new(a[0], a[1]).deflection_series(a[2])]),
        "ellis" => f(&[
            EllisWormhole::new(a[0]).deflection(a[1]),
            spherical::ellip_k(a[0] / a[1]),
        ]),
        "eq_deflection" => {
            let d = geodesic::equatorial_deflection(
                &KerrNewman::new(a[0], a[1], a[2]),
                a[3],
                a[4],
                a[5],
                OPTS,
            );
            f(&[d.alpha, d.trace.norm_drift])
        }
        "circular" => {
            // m a q pro lo hi | photon orbit, isco
            let k = KerrNewman::new(a[0], a[1], a[2]);
            let p = a[3] > 0.0;
            let ph = circular::photon_orbit(&k, p, a[4], a[5]);
            f(&[ph, circular::isco(&k, p, ph * 1.0001, a[5])])
        }
        "measured" => {
            // M chi, their covariance (MM Mχ χχ) | horizon, ISCO, photon orbit: value σ bias each; correlation of the first two
            let x = Uncertain::correlated([a[0], a[1]], [[a[2], a[3]], [a[3], a[4]]]).expect("cov");
            let t = MeasuredHole::from_spin(x[0], x[1])
                .through(|h| [h.horizons().0, h.isco_kerr(true), h.photon_orbit_kerr(true)]);
            let mut o = vec![];
            for u in t.out {
                o.extend([u.v, u.sigma(), u.bias()]);
            }
            o.push(t.out[0].correlation(&t.out[1]));
            f(&o)
        }
        "signs" => {
            // S1 S2 S3 | Riemann, lowered, Ricci, scalar, metric
            let c = Conventions::from_signs(a[0] > 0.0, a[1] > 0.0, a[2] > 0.0);
            let all = [
                Object::Riemann,
                Object::RiemannLowered,
                Object::Ricci,
                Object::RicciScalar,
                Object::Metric,
            ];
            f(&all.map(|o| c.sign(o)))
        }
        "mino" => {
            // m a q e l carter mu2 | r θ | λ
            let k = KerrNewman::new(a[0], a[1], a[2]);
            let c = Constants {
                e: a[3],
                l: a[4],
                carter: a[5],
                mu2: a[6],
            };
            let pr = k.radial_potential(a[7], &c).max(0.0).sqrt();
            let pt = k.polar_potential(a[8], &c).max(0.0).sqrt();
            let o = k.integrate_mino(
                [0.0, a[7], a[8], 0.0, a[10] * pr, a[11] * pt],
                &c,
                a[9],
                OPTS,
                |_| None,
                |_, _| {},
            );
            f(&o.y)
        }
        // grkit-methods
        "kerr_series" => f(&[lens::kerr_series(a[0], a[1], a[2])]),
        "patch_series" => f(&[lens::patch_series(a[0])]),
        "spline" => {
            // n, x.., y.., t
            let n = a[0] as usize;
            let (x, y) = (&a[1..1 + n], &a[1 + n..1 + 2 * n]);
            let m = binary::spline_second_derivatives(x, y);
            let t = a[1 + 2 * n];
            let (v, d) = binary::spline_eval(x, y, &m, t);
            let k = binary::locate(x, t).map_or(-1.0, |k| k as f64);
            let mut o = vec![v, d, k];
            o.extend(&m);
            f(&o)
        }
        "hole.term" => {
            let h = hole(&a);
            let (g, l) = h.term::<f64>(&[a[8], a[9], a[10], a[11]]);
            f(&[g, l[0], l[1], l[2], l[3], h.horizon()])
        }
        "kepler_pair" => {
            let p = binary::SuperposedKerrSchild::kepler_pair(a[0], 0.0, a[1], 0.0, a[2], a[3]);
            f(&[p.total_mass(), p.separation(a[4])])
        }
        "pair.g" => {
            let s = binary::SuperposedKerrSchild::new(vec![hole(&a[0..8]), hole(&a[8..16])]);
            metric_all(&s, &[a[16], a[17], a[18], a[19]], "g")
        }
        "t4" => {
            let t = pn::TaylorT4 {
                m1: a[0],
                m2: a[1],
                chi1: a[2],
                chi2: a[3],
                order: 7,
            };
            let mut v = t.coefficients(a[4]).to_vec();
            v.push(t.xdot(a[4]));
            v.push(t.separation(a[4]));
            f(&v)
        }
        // grkit-match
        "patch" => {
            // m, b, rho1, rho2
            let p = gm::Patch::new(a[0]);
            f(&[
                p.sweep_from_turning(a[1], a[2]),
                p.sweep_from_turning_by_quadrature(a[1], a[2]),
                p.sweep_between(a[1], a[2], a[3]),
                p.time_between(a[1], a[2], a[3]),
                p.deflection(a[1]),
                gm::patch_turning_sweep(&p, a[1], a[2], a[3]),
            ])
        }
        "patch.image" => {
            let (b, t) = gm::Patch::new(a[0]).image(a[1], a[2], a[3]);
            f(&[b, t])
        }
        "views" => {
            // m, isotropic rho_o, theta, surface (patch radius), surface (areal)
            let s = Schwarzschild::new(a[0]);
            let sw = |x: gm::Seen| match x {
                gm::Seen::Sky { sweep } => sweep,
                gm::Seen::Body => -1.0,
            };
            let p = gm::Patch::new(a[0]).view(a[1], a[2], a[3]);
            let g = gm::gr_view(&s, s.areal_radius(a[1]), a[2], a[4]);
            f(&[
                sw(p),
                sw(g),
                gm::seen_bend(p, a[2]),
                gm::seen_bend(g, a[2]),
                gm::born_bend(a[0], a[1], a[2]),
            ])
        }
        "ring" => {
            let r = gm::einstein_ring(a[0], a[1]);
            f(&[r.0, r.1, r.2])
        }
        "dark" => {
            let d = gm::dark_disc(a[0], a[1], a[2]);
            f(&[d.0, d.1])
        }
        // grkit-schwarzschild
        "schw" => {
            // m, b, r1, r2
            let s = Schwarzschild::new(a[0]);
            f(&[
                s.sweep_from_periapsis(a[1], a[2]),
                s.sweep_between(a[1], a[2], a[3]),
                s.time_between(a[1], a[2], a[3]),
                s.deflection(a[1]),
                s.periapsis(a[1]),
            ])
        }
        "schw.image" => {
            let m = Schwarzschild::new(a[0]).image(a[1], a[2], a[3], a[4] as u32);
            f(&[m.b, m.sweep, m.time, m.excess, m.periapsis])
        }
        // grkit-prec
        "ball" => match w[0] {
            "4" => balls::<4>(w[1], &a[1..]),
            "8" => balls::<8>(w[1], &a[1..]),
            _ => balls::<16>(w[1], &a[1..]),
        },
        "dd" => {
            let (x, y) = (Dd { hi: a[0], lo: a[1] }, Dd { hi: a[2], lo: a[3] });
            let mut v = vec![];
            for d in [
                x.add_dd(y),
                x.mul_dd(y),
                x.div_dd(y),
                x.sqrt_dd(),
                x.exp_dd(),
                x.ln_dd(),
                x.mul_f64(a[2]),
                x.neg_dd(),
            ] {
                v.extend([d.hi, d.lo]);
            }
            f(&v)
        }
        "dyadic" => f(&[grkit_prec::dyadic_to_f64(i(0), i(1) as i32)]),
        "mag" => {
            let m = Mag::from_f64_up(a[0]);
            vec![
                mag(&m),
                format!("{:?}", m.to_f64_up()),
                format!("{:?}", m.log2()),
                mag(&m.pow_up(a[1] as u32)),
            ]
        }
        "mag.f64" => {
            let m = Mag::from_u128(i(0) as u128, i(1) as i64, true);
            vec![mag(&m), format!("{:?}", m.to_f64_up())]
        }
        "iv" => {
            let (x, y) = (Iv::point(a[0]), Iv::point(a[1]));
            let mut v = vec![];
            for d in [x.add(&y), x.mul(&y), x.div(&y), x.ln()] {
                v.extend([d.lo, d.hi]);
            }
            f(&v)
        }
        "cells" => {
            // a start, then steps
            let mut c = CellPos::new(a[0]);
            for d in &a[1..] {
                c.add(*d);
            }
            vec![
                format!("{}", c.cell),
                format!("{:?}", c.off),
                format!("{}", c.to_fixed().0),
                format!("{:?}", c.to_fixed().to_f64()),
            ]
        }
        "fixed" => {
            // x, y, n
            let (x, y) = (Fixed::from_f64(a[0]), Fixed::from_f64(a[1]));
            let n = i(2) as i64;
            vec![
                format!("{}", x.0),
                format!("{}", x.add(&y).0),
                format!("{}", x.sub(&y).0),
                format!("{}", x.mul_i64(n).0),
                format!("{:?}", x.to_f64()),
            ]
        }
        "arrival" => {
            let c = Arrival {
                r1: (i(0), i(1) as i32),
                r2: (i(2), i(3) as i32),
                tick_log2: i(4) as i32,
                n: i(5) as i64,
            };
            let (b, r) = decide::escalate(&c);
            let t: Ball<8> = grkit_prec::problems::arrival_ticks(&c);
            let d: Option<bool> = grkit_prec::problems::arrived::<Ball<8>>(&c);
            vec![format!("{b}"), format!("{r:?}"), ball(&t), format!("{d:?}")]
        }
        "rk4" => {
            // a e l q r0 h_log2 steps
            let o = KerrOrbit {
                a: a[0],
                e: a[1],
                l: a[2],
                q: a[3],
                r0: a[4],
            };
            let mut y = kerr_initial::<Dd>(&o);
            kerr_rk4(&o, &mut y, a[5] as i32, a[6] as usize);
            let (cr, cz) = kerr_constraints(&o, &y);
            let mut v: Vec<f64> = y.iter().map(|x| x.to_f64()).collect();
            v.extend([cr.to_f64(), cz.to_f64()]);
            f(&v)
        }
        "kerr_cf64" => {
            let o = KerrOrbit {
                a: a[0],
                e: a[1],
                l: a[2],
                q: a[3],
                r0: 0.0,
            };
            let k = KerrCf::<f64>::new(&o);
            let mut v = vec![k.radial_period(), k.polar_period(), k.mean_dt_dlambda()];
            v.extend(k.at(&a[4]));
            f(&v)
        }
        _ => more::call(name, &a, w).unwrap_or_else(|| algorithms::call(name, &a, w)),
    }
}

fn main() {
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in std::io::stdin().lock().lines() {
        let line = line.expect("input");
        let w: Vec<&str> = line.split_whitespace().collect();
        if let Some((name, rest)) = w.split_first() {
            writeln!(out, "{}", call(name, rest).join(" ")).expect("output");
        }
    }
}
