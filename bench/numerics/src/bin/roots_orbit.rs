//! Kepler's equation (elliptic and universal), Kerr disc crossings, lensed images and circular-orbit radii: the
//! kits' other root searches, by every method and by the closed or one-shot forms that replace a search.
use grkit_render::kerr::cx::C64;
use grkit_render::kerr::disc::Path;
use grkit_render::kerr::ell::{rf, rf_c, Jac};
use grkit_render::kerr::ray::{Hole, Station};
use grkit_render::kerr::roots::{roots, Roots};
use grkit_schwarzschild::Schwarzschild;
use numerics_bench::roots::*;
use numerics_bench::util::*;
use std::f64::consts::PI;

fn row(case: &str, par: &str, name: &str, t: &Tally) -> String {
    format!(
        "{case},{par},{name},{:.3},{},{},{},{},{:.3e},{:.3e}",
        t.mean(),
        t.q(0.999),
        t.max(),
        t.wrong,
        t.evals.len(),
        t.err_med(),
        t.err_max()
    )
}

// ---------------------------------------------------------------- Kepler

/// `x − sin x`, without cancellation for small `x`.
fn x_minus_sin(x: f64) -> f64 {
    if x.abs() > 0.6 {
        return x - libm::sin(x);
    }
    let z = x * x;
    // Σ (−1)^k x^(2k+3)/(2k+3)!
    x * z / 6.0
        * (1.0
            - z / 20.0
                * (1.0
                    - z / 42.0
                        * (1.0
                            - z / 72.0
                                * (1.0 - z / 110.0 * (1.0 - z / 156.0 * (1.0 - z / 210.0))))))
}
/// `E − e sin E − M` and its slope, formed as `(1−e)E + e(E − sin E) − M`: the two parts are positive, so near
/// periapsis of a long ellipse nothing large cancels but `M` itself.
fn kepler_exact(e: f64, m: f64, x: f64) -> (f64, f64) {
    let s = libm::sin(0.5 * x);
    (
        ((1.0 - e) * x + e * x_minus_sin(x)) - m,
        (1.0 - e) + 2.0 * e * s * s,
    )
}
fn kepler_plain(e: f64, m: f64, x: f64) -> (f64, f64) {
    (x - e * libm::sin(x) - m, 1.0 - e * libm::cos(x))
}
/// Markley 1995: a cubic from a Padé form of the sine, then one fifth-order correction. No iteration.
fn markley_start(e: f64, m: f64) -> f64 {
    let alpha = (3.0 * PI * PI + 1.6 * PI * (PI - m) / (1.0 + e)) / (PI * PI - 6.0);
    let d = 3.0 * (1.0 - e) + alpha * e;
    let q = 2.0 * alpha * d * (1.0 - e) - m * m;
    let r = 3.0 * alpha * d * (d - 1.0 + e) * m + m * m * m;
    let c = libm::cbrt(r + libm::sqrt(q * q * q + r * r));
    let w = c * c;
    (2.0 * r * w / (w * w + w * q + q * q) + m) / d
}
fn fifth(e: f64, x: f64, f0: f64, f1: f64) -> f64 {
    let f2 = e * libm::sin(x);
    let f3 = 1.0 - f1;
    let d3 = -f0 / (f1 - 0.5 * f0 * f2 / f1);
    let d4 = -f0 / (f1 + 0.5 * d3 * f2 + d3 * d3 * f3 / 6.0);
    -f0 / (f1 + 0.5 * d4 * f2 + d4 * d4 * f3 / 6.0 - d4 * d4 * d4 * f2 / 24.0)
}
fn kepler_truth(e: f64, m: f64, x0: f64) -> Mp {
    let p = 240;
    let (e, m) = (mp(p, e), mp(p, m));
    let mut x = mp(p, x0);
    // bracketed Newton from above on the convex stretch: start at the plain answer or M + e
    for k in 0..200 {
        let (s, c) = x.clone().sin_cos(mp(p, 0.0));
        let f: Mp = Mp::with_val(p, &x - Mp::with_val(p, &e * &s)) - &m;
        let d: Mp = 1.0 - Mp::with_val(p, &e * &c);
        let st = Mp::with_val(p, &f / &d);
        x -= &st;
        if st.is_zero() || (k > 3 && st.clone().abs() < Mp::with_val(p, x.clone().abs() * 1e-60)) {
            break;
        }
    }
    x
}

fn kepler(out: &mut Vec<String>) {
    // (label, 1−e range in powers of ten, M range in powers of ten or None for uniform on (0, π))
    let cases: [(&str, (f64, f64), Option<(f64, f64)>); 4] = [
        ("e uniform to 0.9", (0.0, 0.0), None),
        ("1-e = 1e-8 to 1e-1, any M", (-8.0, -1.0), None),
        (
            "1-e = 1e-8 to 1e-1, near periapsis",
            (-8.0, -1.0),
            Some((-12.0, -0.5)),
        ),
        (
            "1-e = 1e-16 to 1e-8, near periapsis",
            (-15.95, -8.0),
            Some((-24.0, -1.0)),
        ),
    ];
    let hs: Vec<_> = cases
        .into_iter()
        .enumerate()
        .map(|(k, (lab, er, mr))| {
            std::thread::spawn(move || {
                let mut names: Vec<String> = vec![
                    "SRKit main (16 Newton steps)".into(),
                    "SRKit repaired (steps held to M ± e)".into(),
                ];
                let gen: Vec<(Method, bool)> = Method::ALL
                    .iter()
                    .flat_map(|m| [(*m, false)])
                    .chain([(Method::NewtonEarly, true)])
                    .collect();
                for (m, ex) in &gen {
                    names.push(format!(
                        "{}{}",
                        m.name(),
                        if *ex {
                            ", residual without cancellation"
                        } else {
                            ""
                        }
                    ));
                }
                names.push("Markley, one shot".into());
                names.push("Markley, one shot, residual without cancellation".into());
                names.push("Markley start, then Newton without cancellation".into());
                let mut tl = vec![Tally::default(); names.len()];
                let mut g = Rng::new(100 + k as u64);
                for i in 0..100_000 {
                    let e = if er.0 == 0.0 {
                        g.r(0.0, 0.9)
                    } else {
                        1.0 - g.lg(er.0, er.1)
                    };
                    let m = match mr {
                        None => g.r(0.0, PI),
                        Some((a, b)) => g.lg(a, b),
                    };
                    let (lo, hi) = ((m - e).max(0.0), (m + e).min(PI));
                    let mut res: Vec<(f64, u32)> = vec![];
                    res.push((srkit_core::kepler::eccentric_anomaly(m, e), {
                        let mut x = m + e * libm::sin(m);
                        let mut n = 0;
                        for _ in 0..16 {
                            let (f, d) = kepler_plain(e, m, x);
                            n += 1;
                            let s = f / d;
                            x -= s;
                            if s.abs() < 1e-15 {
                                break;
                            }
                        }
                        n
                    }));
                    res.push((srkit_core_kepler::kepler::eccentric_anomaly(m, e), {
                        let mut x = m + e * libm::sin(m);
                        let mut n = 0;
                        for st in 1..=64 {
                            let (f, d) = kepler_plain(e, m, x);
                            n += 1;
                            let s = f / d;
                            let done = s.abs() < 1e-15
                                || (st >= 16
                                    && f.abs() <= 4.0 * f64::EPSILON * (m.abs() + x.abs()));
                            x = (x - s).min(m + e).max(m - e);
                            if done {
                                break;
                            }
                        }
                        n
                    }));
                    for (me, ex) in &gen {
                        let mut n = 0;
                        let x = solve(
                            *me,
                            |x| {
                                n += 1;
                                if *ex {
                                    kepler_exact(e, m, x)
                                } else {
                                    kepler_plain(e, m, x)
                                }
                            },
                            lo,
                            hi,
                            m + e * libm::sin(m),
                        );
                        res.push((x, n));
                    }
                    let x0 = markley_start(e, m);
                    let (f, d) = kepler_plain(e, m, x0);
                    res.push((x0 + fifth(e, x0, f, d), 1));
                    let (f, d) = kepler_exact(e, m, x0);
                    res.push((x0 + fifth(e, x0, f, d), 1));
                    {
                        let mut x = x0;
                        let mut n = 0;
                        for _ in 0..8 {
                            let (f, d) = kepler_exact(e, m, x);
                            n += 1;
                            let s = f / d;
                            x -= s;
                            if s.abs() <= TOL * x {
                                break;
                            }
                        }
                        res.push((x, n));
                    }
                    let tr = if i % 50 == 0 {
                        Some(kepler_truth(e, m, res[res.len() - 1].0))
                    } else {
                        None
                    };
                    let good = res[res.len() - 1].0;
                    for (j, (x, n)) in res.iter().enumerate() {
                        tl[j].evals.push(*n);
                        if !((x - good).abs() <= 1e-5 * good) {
                            tl[j].wrong += 1;
                        }
                        if let Some(t) = &tr {
                            tl[j]
                                .errs
                                .push((Mp::with_val(240, t - *x) / t).to_f64().abs());
                        }
                    }
                }
                names
                    .iter()
                    .zip(&tl)
                    .map(|(n, t)| row("kepler", &lab.replace(',', ";"), &n.replace(',', ";"), t))
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for h in hs {
        out.extend(h.join().unwrap());
    }
}

// ---------------------------------------------------------------- universal Kepler equation (srkit-gravity)

fn stumpff(z: f64) -> (f64, f64) {
    // as srkit-gravity: a series near zero, closed forms elsewhere
    if z.abs() < 0.5 {
        let (mut c, mut s, mut tc, mut ts) = (0.0, 0.0, 0.5, 1.0 / 6.0);
        for k in 0..12 {
            c += tc;
            s += ts;
            let j = 2.0 * k as f64;
            tc *= -z / ((j + 3.0) * (j + 4.0));
            ts *= -z / ((j + 4.0) * (j + 5.0));
        }
        (c, s)
    } else if z > 0.0 {
        let q = z.sqrt();
        let h = libm::sin(0.5 * q);
        (2.0 * h * h / z, (q - libm::sin(q)) / (z * q))
    } else {
        let q = (-z).sqrt();
        ((libm::cosh(q) - 1.0) / -z, (libm::sinh(q) - q) / (-z * q))
    }
}
/// Steps: srkit-gravity's search (guess, bracket by doubling, then rtsafe from the middle), the same guess and bracket
/// but starting from the guess, and Conway's Laguerre iteration.
fn universal(out: &mut Vec<String>) {
    let names = [
        "srkit-gravity (bracket; then rtsafe from its middle)",
        "Newton from a better guess; kit's search as fallback",
        "Laguerre-Conway n=5 from a better guess; kit's search as fallback",
    ];
    for (lab, kind) in [("ellipse e to 0.999", 0), ("hyperbola e 1.001 to 10", 1)] {
        let mut tl = vec![Tally::default(); 3];
        let mut fell = [0u32; 2];
        let mut g = Rng::new(9 + kind);
        for _ in 0..100_000 {
            // start at periapsis distance 1; mu = 1; a random point of the orbit as the start
            let e = if kind == 0 {
                1.0 - g.lg(-3.0, 0.0)
            } else {
                1.0 + g.lg(-3.0, 0.95)
            };
            let a = 1.0 / (1.0 - e);
            let (r0, sigma0) = if kind == 0 {
                let x = g.r(-PI, PI);
                (a * (1.0 - e * libm::cos(x)), a.sqrt() * e * libm::sin(x))
            } else {
                let x = g.r(-3.0, 3.0);
                (
                    a * (1.0 - e * libm::cosh(x)),
                    (-a).sqrt() * e * libm::sinh(x),
                )
            };
            let alpha = 1.0 / a;
            let dt = if kind == 0 {
                g.r(-0.5, 0.5) * 2.0 * PI * a * a.sqrt()
            } else {
                g.lg(-2.0, 3.0) * if g.u() < 0.5 { 1.0 } else { -1.0 }
            };
            let om = 1.0 - alpha * r0;
            let kep = |x: f64| {
                let z = alpha * x * x;
                let (c, s) = stumpff(z);
                let f = sigma0 * x * x * c + om * x * x * x * s + r0 * x - dt;
                let f = if f.is_finite() {
                    f
                } else {
                    x.signum() * f64::INFINITY
                };
                let d = sigma0 * x * (1.0 - z * s) + om * x * x * c + r0;
                let dd = sigma0 * (1.0 - z * c) + om * x * (1.0 - z * s);
                (f, d, dd)
            };
            let chi0 = if alpha > 0.0 { alpha * dt } else { dt / r0 };
            let mut n = 1;
            let f0 = kep(chi0).0;
            let mut step = chi0.abs().max(1e-3 * (dt / r0).abs());
            let (mut lo, mut hi);
            if f0 < 0.0 {
                lo = chi0;
                hi = chi0 + step;
                n += 1;
                while kep(hi).0 < 0.0 {
                    lo = hi;
                    step *= 2.0;
                    hi += step;
                    n += 1;
                }
            } else {
                hi = chi0;
                lo = chi0 - step;
                n += 1;
                while kep(lo).0 > 0.0 {
                    hi = lo;
                    step *= 2.0;
                    lo -= step;
                    n += 1;
                }
            }
            let mut res = [0.0; 3];
            let mut c0 = n;
            res[0] = rtsafe(
                |x| {
                    c0 += 1;
                    let k = kep(x);
                    (k.0, k.1)
                },
                lo,
                hi,
                0.5 * (lo + hi),
            );
            // from a better guess with no bracket walk; if 12 steps do not settle it, the kit's own search takes over
            let guess = if alpha > 0.0 {
                chi0
            } else {
                // far out on a hyperbola chi grows as a logarithm of time (Bate, Mueller and White 1971, eq. 4.5-11)
                let sg = dt.signum();
                let q = -2.0 * alpha * dt / (sigma0 + sg * (-a).sqrt() * om);
                let far = if q > 0.0 {
                    sg * (-a).sqrt() * libm::log(q)
                } else {
                    f64::NAN
                };
                if far.is_finite() && far * sg > 0.0 && far.abs() < chi0.abs() {
                    far
                } else {
                    chi0
                }
            };
            for lag in [false, true] {
                let mut x = guess;
                let mut c = 0;
                let mut ok = false;
                for _ in 0..12 {
                    let (f, d, dd) = kep(x);
                    c += 1;
                    let s = if lag {
                        let q = (16.0 * d * d - 20.0 * f * dd).abs().sqrt();
                        5.0 * f / (d + q)
                    } else {
                        f / d
                    };
                    x -= s;
                    if s.abs() <= 4.0 * f64::EPSILON * x.abs().max(1e-300) {
                        ok = true;
                        break;
                    }
                }
                if !ok {
                    c += c0;
                    x = res[0];
                    fell[lag as usize] += 1;
                }
                res[1 + lag as usize] = x;
                tl[1 + lag as usize].evals.push(c);
            }
            tl[0].evals.push(c0);
            let good = bisect(|x| kep(x).0, lo, hi);
            for j in 0..3 {
                let e = ((res[j] - good) / good).abs();
                tl[j].errs.push(e);
                if !(e < 1e-6) {
                    tl[j].wrong += 1;
                }
            }
        }
        println!("universal kepler, {lab}: fallbacks {fell:?}");
        for j in 0..3 {
            out.push(row("universal kepler", lab, names[j], &tl[j]));
        }
    }
}

// ---------------------------------------------------------------- Kerr disc crossing

/// `∫_r^∞ dr/√R`, a copy of `grkit_render::kerr::ray::Radial::mino`.
fn mino(q: &Roots, y: f64) -> f64 {
    match q {
        Roots::Four(x) => {
            let v: [f64; 4] = core::array::from_fn(|i| (y - x[i]).max(0.0).sqrt());
            let (a, b, c) = (
                v[0] * v[1] + v[2] * v[3],
                v[0] * v[2] + v[1] * v[3],
                v[0] * v[3] + v[1] * v[2],
            );
            2.0 * rf(a * a, b * b, c * c)
        }
        Roots::Two(x, p) => {
            let (y1, y2) = ((y - x[0]).max(0.0).sqrt(), (y - x[1]).max(0.0).sqrt());
            let z = (C64::re(y) - *p).sqrt();
            let zb = C64::new(z.re, -z.im);
            let a = y1 * y2 + (z.re * z.re + z.im * z.im);
            let b = z.scale(y1) + zb.scale(y2);
            let c = zb.scale(y1) + z.scale(y2);
            2.0 * rf_c(C64::re(a * a), b * b, c * c).re
        }
        Roots::None(p, r) => {
            let y1 = (C64::re(y) - *p).sqrt();
            let y3 = (C64::re(y) - *r).sqrt();
            let a = y1.abs() * y1.abs() + y3.abs() * y3.abs();
            let b = 2.0 * (y1 * y3).re;
            let c = 2.0 * (y1 * C64::new(y3.re, -y3.im)).re;
            2.0 * rf(a * a, b * b, c * c)
        }
    }
}
/// `r` at `∫_r^∞ dr/√R = g` in closed form, by Jacobi functions (Gralla and Lupsasca 2020, App. B, measured from the
/// largest real root). Two complex pairs go by their case IV.
fn r_closed(q: &Roots, g: f64) -> f64 {
    match q {
        Roots::Four(x) => {
            let [r1, r2, r3, r4] = *x;
            let (r31, r42, r32, r41, r43, r21) =
                (r3 - r1, r4 - r2, r3 - r2, r4 - r1, r4 - r3, r2 - r1);
            // m = r32 r41 /(r31 r42), 1 − m = r43 r21 /(r31 r42)
            let j = Jac::new(r32 * r41 / (r31 * r42), r43 * r21 / (r31 * r42));
            let u = 0.5 * (r31 * r42).sqrt() * (mino(q, r4) - g);
            let (s, _, _) = j.sncndn(u);
            // r − r4 = r43 r41 s²/(r31 − r41 s²)
            r4 + r43 * r41 * s * s / (r31 - r41 * s * s)
        }
        Roots::Two(x, p) => {
            let [r1, r2] = *x;
            let a = ((p.re - r2) * (p.re - r2) + p.im * p.im).sqrt();
            let b = ((p.re - r1) * (p.re - r1) + p.im * p.im).sqrt();
            let r21 = r2 - r1;
            let m = ((a + b) * (a + b) - r21 * r21) / (4.0 * a * b);
            let mc = (r21 * r21 - (a - b) * (a - b)) / (4.0 * a * b);
            let j = Jac::new(m, mc);
            let u = (a * b).sqrt() * (mino(q, r2) - g);
            let (s, c, _) = j.sncndn(u);
            // r − r2 = A r21 (1 − cn)/((B − A) + (B + A) cn), with 1 − cn = sn²/(1 + cn)
            let omc = if c > 0.0 { s * s / (1.0 + c) } else { 1.0 - c };
            r2 + a * r21 * omc / ((b - a) + (b + a) * c)
        }
        Roots::None(p, z) => {
            // roots −b ± i a1 and b ± i a2 (the quartic has no cubic term, so the centres are opposite)
            let (a1, a2, b) = (p.im, z.im, z.re);
            let (cc, dd) = (
                ((a1 - a2) * (a1 - a2) + 4.0 * b * b).sqrt(),
                ((a1 + a2) * (a1 + a2) + 4.0 * b * b).sqrt(),
            );
            let sum = cc + dd;
            let m = 4.0 * cc * dd / (sum * sum);
            let mc = (dd - cc) * (dd - cc) / (sum * sum);
            // either pair will do as the centre (with opposite signs of g0); take the wider one
            let (b, a2, sg) = if a2 >= a1 {
                (b, a2, -1.0)
            } else {
                (-b, a1, 1.0)
            };
            let g0 =
                sg * ((4.0 * a2 * a2 - (cc - dd) * (cc - dd)) / (sum * sum - 4.0 * a2 * a2)).sqrt();
            let j = Jac::new(m, mc);
            // from infinity inwards: r = b + a2 tan(am − arctan g0), with x → ∞ at am = π/2 + arctan g0
            let f_inf = j.f(PI / 2.0 + libm::atan(g0));
            let (s, c, _) = j.sncndn(f_inf - 0.5 * sum * g);
            // tan(am − arctan g0) = (s − g0 c)/(c + g0 s)
            b + a2 * (s - g0 * c) / (c + g0 * s)
        }
    }
}

fn disc(out: &mut Vec<String>) {
    let mut names: Vec<String> = Method::ALL.iter().map(|m| m.name().to_string()).collect();
    names.push("Closed form (Jacobi sn or cn)".into());
    names.push("Closed form, then one Newton step".into());
    let hs: Vec<_> = (0..4u64)
        .map(|k| {
            let nn = names.len();
            std::thread::spawn(move || {
                let mut tl = vec![Tally::default(); nn];
                let mut g = Rng::new(40 + k);
                let mut sample = vec![];
                let mut two_pairs = 0;
                for i in 0..150_000 {
                    let a = if g.u() < 0.3 {
                        1.0 - g.lg(-6.0, 0.0)
                    } else {
                        g.u()
                    };
                    let ro = 4.5 * g.lg(0.0, 3.0);
                    let th = 0.02 + 3.1 * g.u();
                    let sc = g.lg(-1.7, 0.0) * 2.0 / (ro / 10.0).max(1.0);
                    let mut v = [-1.0, sc * 3.0 * (g.u() - 0.5), sc * 3.0 * (g.u() - 0.5)];
                    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    for x in &mut v {
                        *x /= l;
                    }
                    let (hole, u) = (Hole::new(a), g.u());
                    let st = Station::new(&hole, ro, th);
                    let Some(p) = Path::new(&hole, &st, v) else {
                        continue;
                    };
                    let tau = p.total * u;
                    if !tau.is_finite() {
                        continue;
                    }
                    let (lam, eta) = (p.lambda, p.eta);
                    let co = [
                        a * a - eta - lam * lam,
                        2.0 * (eta + (lam - a) * (lam - a)),
                        -a * a * eta,
                    ];
                    let q = roots(co[0], co[1], co[2]);
                    // the leg the crossing is on, as `Path` has it (all rays here go inwards)
                    let rmax = match q {
                        Roots::Four(x) => x[3],
                        Roots::Two(x, _) => x[1],
                        Roots::None(..) => f64::NEG_INFINITY,
                    };
                    let m_ro = mino(&q, ro);
                    let (target, rl, rh) = if p.escapes {
                        let lo = rmax.min(ro);
                        let m_lo = mino(&q, lo);
                        if tau <= m_lo - m_ro {
                            (m_ro + tau, lo, ro)
                        } else {
                            (2.0 * m_lo - m_ro - tau, lo, f64::INFINITY)
                        }
                    } else {
                        (m_ro + tau, hole.rp, ro)
                    };
                    if !(target > 0.0) {
                        continue;
                    }
                    if matches!(q, Roots::None(..)) {
                        two_pairs += 1;
                    }
                    let big = |r: f64| ((r * r + co[0]) * r + co[1]) * r + co[2];
                    let eval = |x: f64| {
                        let r = 1.0 / x;
                        let b = big(r);
                        (
                            mino(&q, r) - target,
                            if b > 0.0 { r * r / b.sqrt() } else { f64::NAN },
                        )
                    };
                    let (xl, xh) = (if rh.is_finite() { 1.0 / rh } else { 0.0 }, 1.0 / rl);
                    let mut x0 = target.max(xl).min(xh);
                    if x0 <= xl || x0 >= xh {
                        x0 = 0.5 * (xl + xh);
                    }
                    let good = {
                        let (mut a, mut b) = (xl, xh);
                        for _ in 0..200 {
                            let m = 0.5 * (a + b);
                            if !(m > a && m < b) {
                                break;
                            }
                            if eval(m).0 > 0.0 {
                                b = m
                            } else {
                                a = m
                            }
                        }
                        1.0 / (0.5 * (a + b))
                    };
                    let mut res = vec![];
                    for m in Method::ALL {
                        let mut n = 0;
                        let xl2 = if xl == 0.0 && !m.uses_slope() {
                            1e-3 * target
                        } else {
                            xl
                        };
                        let x = solve(
                            m,
                            |x| {
                                n += 1;
                                eval(x)
                            },
                            xl2,
                            xh,
                            x0,
                        );
                        res.push((1.0 / x, n));
                    }
                    // work of the closed form: the Mino integral at the turning point and one Jacobi evaluation, called 2
                    let r = r_closed(&q, target);
                    res.push((r, 2));
                    let (f, d) = eval(1.0 / r);
                    let polished = 1.0 / (1.0 / r - f / d);
                    res.push((
                        if polished >= rl && polished <= rh {
                            polished
                        } else {
                            r
                        },
                        3,
                    ));
                    for (j, (r, n)) in res.iter().enumerate() {
                        tl[j].evals.push(*n);
                        let e = (r / good - 1.0).abs();
                        tl[j].errs.push(e);
                        if !(e < 1e-6) {
                            tl[j].wrong += 1;
                            if j == Method::ALL.len() && std::env::var("DBG").is_ok() {
                                println!("{q:?} target {target} good {good} got {r}");
                            }
                        }
                    }
                    if i % 1000 == 0 {
                        sample.push(format!(
                            "{a:?},{lam:?},{eta:?},{target:?},{rl:?},{good:?},{:?},{:?},{:?}",
                            res[2].0,
                            res[res.len() - 2].0,
                            res[res.len() - 1].0
                        ));
                    }
                }
                (tl, sample, two_pairs)
            })
        })
        .collect();
    let mut tl = vec![Tally::default(); names.len()];
    let mut s = vec!["a,lambda,eta,target,r_low,bisect,newton,closed,closed_newton".to_string()];
    let mut tp = 0;
    for h in hs {
        let (t, x, n) = h.join().unwrap();
        for (a, b) in tl.iter_mut().zip(t) {
            a.merge(b);
        }
        s.extend(x);
        tp += n;
    }
    std::fs::write("results/disc_sample.csv", s.join("\n") + "\n").unwrap();
    println!("disc crossings: {tp} rays with two complex pairs");
    for (n, t) in names.iter().zip(&tl) {
        out.push(row(
            "kerr disc crossing",
            "random rays",
            &n.replace(',', ";"),
            t,
        ));
    }
}

// ---------------------------------------------------------------- lensed images round a Schwarzschild hole

/// The azimuth swept outwards from periapsis to `r`, given `y = ln(b/b_c − 1)` instead of `b`: the same closed form as
/// `grkit_schwarzschild`, with `δ = (b − b_c)/b` formed from `y`, so the photon ring keeps its digits.
fn sweep_log(y: f64, r: f64) -> f64 {
    let ex = libm::exp(y);
    let bc = 27f64.sqrt();
    let b = bc * (1.0 + ex);
    let delta = ex / (1.0 + ex);
    let x = 2.0 * libm::asin((0.5 * delta).sqrt()) / 3.0;
    let k = 2.0 * b / 3f64.sqrt();
    let (rp, rneg, gap) = (
        k * libm::cos(PI / 3.0 - x),
        -k * libm::cos(x),
        2.0 * b * libm::sin(x),
    );
    let c32 = gap * -rneg / (b * b);
    if r < rp {
        return 0.0;
    }
    let (u, y2) = (1.0 / r, (r - rp) / (r * rp));
    let au1 = -1.0 / rneg;
    let s = 1.0 / rp + au1;
    2.0 * y2.sqrt() * grkit_num::carlson_rf((u + au1) * c32, s * c32, (c32 + 2.0 * y2) * s)
}
fn rf_mp(p: u32, x: Mp, y: Mp, z: Mp) -> Mp {
    let (mut x, mut y, mut z) = (x, y, z);
    for _ in 0..(p / 2 + 8) {
        // each step shrinks the spread by 4: plain duplication to full precision
        let (sx, sy, sz) = (x.clone().sqrt(), y.clone().sqrt(), z.clone().sqrt());
        let l =
            Mp::with_val(p, &sx * &sy) + Mp::with_val(p, &sy * &sz) + Mp::with_val(p, &sz * &sx);
        x = (x + &l) / 4;
        y = (y + &l) / 4;
        z = (z + &l) / 4;
    }
    1 / x.sqrt()
}
fn sweep_mp(y: &Mp, r: f64) -> Mp {
    let p = 200;
    let ex = y.clone().exp();
    let bc = mp(p, 27.0).sqrt();
    let b = bc * (1u32 + ex.clone());
    let delta = ex.clone() / (1u32 + ex);
    let x: Mp = 2 * Mp::with_val(p, delta / 2).sqrt().asin() / 3;
    let k: Mp = 2 * b.clone() / mp(p, 3.0).sqrt();
    let pi3 = Mp::with_val(p, rug::float::Constant::Pi) / 3;
    let co: Mp = pi3 - x.clone();
    let rp: Mp = k.clone() * co.cos();
    let rneg = -k * x.clone().cos();
    let gap: Mp = 2 * b.clone() * x.sin();
    let c32: Mp = gap * -rneg.clone() / Mp::with_val(p, &b * &b);
    let r = mp(p, r);
    let u: Mp = 1 / r.clone();
    let y2: Mp = Mp::with_val(p, &r - &rp) / Mp::with_val(p, &r * &rp);
    let au1: Mp = -1 / rneg;
    let s: Mp = 1 / rp + au1.clone();
    let a: Mp = (u + au1) * c32.clone();
    let c: Mp = (c32.clone() + 2 * y2.clone()) * s.clone();
    2 * y2.sqrt() * rf_mp(p, a, s * c32, c)
}
fn images(out: &mut Vec<String>) {
    let sch = Schwarzschild::new(1.0);
    let bc = sch.critical_impact_parameter();
    for order in [1u32, 2, 4, 8] {
        let ms: Vec<Method> = Method::ALL
            .iter()
            .copied()
            .filter(|m| !m.uses_slope())
            .collect();
        let mut names: Vec<String> = vec!["GRKit image() (bisection in b to the last bit)".into()];
        names.extend(ms.iter().map(|m| format!("{} in b", m.name())));
        names.extend(
            [Method::Chandrupatla, Method::Brent]
                .iter()
                .map(|m| format!("{} in ln(b/bc-1)", m.name())),
        );
        let mut tl = vec![Tally::default(); names.len()];
        let mut g = Rng::new(order as u64);
        for _ in 0..1000 {
            let (re, ro, dphi) = (g.r(6.0, 30.0), g.lg(1.0, 3.0), g.r(0.05, PI));
            let target = 2.0 * PI * libm::ceil(0.5 * order as f64)
                + if order % 2 == 0 { dphi } else { -dphi };
            let edge = sch.impact_parameter(re.min(ro), 1.0);
            let f =
                |b: f64| target - sch.sweep_from_periapsis(b, re) - sch.sweep_from_periapsis(b, ro);
            if f(edge) <= 0.0 {
                continue;
            }
            let fl = |y: f64| target - sweep_log(y, re) - sweep_log(y, ro);
            let ye = libm::log((edge - bc) / bc);
            let ylo = -80.0;
            // truth: secant in y at 200 bits
            let t = {
                let p = 200;
                let mut y1 = mp(p, brent(&fl, ylo, ye));
                let mut y0 = Mp::with_val(p, &y1 + 1e-6);
                let fm = |y: &Mp| target - sweep_mp(y, re) - sweep_mp(y, ro);
                let mut f0: Mp = fm(&y0);
                for _ in 0..7 {
                    let f1: Mp = fm(&y1);
                    let d = Mp::with_val(p, &f1 - &f0);
                    if d.is_zero() {
                        break;
                    }
                    let ny = Mp::with_val(
                        p,
                        &y1 - Mp::with_val(p, &f1 * Mp::with_val(p, &y1 - &y0)) / d,
                    );
                    y0 = y1;
                    f0 = f1;
                    y1 = ny;
                }
                y1.exp()
            };
            let mut res: Vec<(f64, u32)> = vec![];
            let im = sch.image(re, ro, dphi, order);
            res.push((im.b / bc - 1.0, {
                let (mut a, mut b) = (bc, edge);
                let mut n = 0;
                for _ in 0..200 {
                    let m = 0.5 * (a + b);
                    if !(m > a && m < b) {
                        break;
                    }
                    n += 1;
                    if f(m) <= 0.0 {
                        a = m
                    } else {
                        b = m
                    }
                }
                n
            }));
            for m in &ms {
                let mut n = 0;
                let b = solve(
                    *m,
                    |b| {
                        n += 1;
                        (f(b), 0.0)
                    },
                    bc * (1.0 + 4e-16),
                    edge,
                    0.0,
                );
                res.push((b / bc - 1.0, n));
            }
            for m in [Method::Chandrupatla, Method::Brent] {
                let mut n = 0;
                let y = solve(
                    m,
                    |y| {
                        n += 1;
                        (fl(y), 0.0)
                    },
                    ylo,
                    ye,
                    0.0,
                );
                res.push((libm::exp(y), n));
            }
            for (j, (d, n)) in res.iter().enumerate() {
                tl[j].evals.push(*n);
                let e = (Mp::with_val(200, &t - *d) / &t).to_f64().abs();
                tl[j].errs.push(e);
                if !(e < 1e-3) {
                    tl[j].wrong += 1;
                }
            }
        }
        for (n, t) in names.iter().zip(&tl) {
            out.push(row("lensed image", &format!("order {order}"), n, t));
        }
    }
}

// ---------------------------------------------------------------- circular orbits in any metric

fn circular(out: &mut Vec<String>) {
    use grkit_metric::circular::{de_dr, isco};
    use grkit_metric::kerr_newman::KerrNewman;
    let ms: Vec<Method> = Method::ALL
        .iter()
        .copied()
        .filter(|m| !m.uses_slope())
        .collect();
    let mut tl = vec![Tally::default(); ms.len() + 1];
    let mut g = Rng::new(3);
    for _ in 0..400 {
        let k = KerrNewman::kerr(1.0, g.r(0.0, 0.998));
        for pro in [true, false] {
            let truth = k.isco_kerr(pro);
            let ph = k.photon_orbit_kerr(pro);
            let (lo, hi) = (ph + 0.3 * (truth - ph), 12.0);
            let r = isco(&k, pro, lo, hi);
            let n = {
                let (mut a, mut b, mut n) = (lo, hi, 2);
                loop {
                    let m = 0.5 * (a + b);
                    if m <= a || m >= b {
                        break;
                    }
                    n += 1;
                    if de_dr(&k, m, pro) > 0.0 {
                        b = m
                    } else {
                        a = m
                    }
                }
                n
            };
            tl[0].evals.push(n);
            tl[0].errs.push((r / truth - 1.0).abs());
            for (j, m) in ms.iter().enumerate() {
                let mut n = 0;
                let r = solve(
                    *m,
                    |r| {
                        n += 1;
                        (de_dr(&k, r, pro), 0.0)
                    },
                    lo,
                    hi,
                    0.0,
                );
                tl[j + 1].evals.push(n);
                tl[j + 1].errs.push((r / truth - 1.0).abs());
            }
        }
    }
    out.push(row(
        "isco any metric",
        "Kerr a to 0.998",
        "GRKit circular::isco (bisection to the last bit)",
        &tl[0],
    ));
    for (m, t) in ms.iter().zip(&tl[1..]) {
        out.push(row("isco any metric", "Kerr a to 0.998", m.name(), t));
    }
}

/// The rays on which Newton bounces for all 200 steps (GRKit's branch claude/disc-search-run-out-2026-12-23), with the
/// radii its test takes from mpmath.
fn recorded(out: &mut Vec<String>) {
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
    let mut tl = vec![Tally::default(); Method::ALL.len() + 1];
    for (a, ro, th, d, k, truth) in rays {
        let hole = Hole::new(a);
        let st = Station::new(&hole, ro, th);
        let p = Path::new(&hole, &st, d).unwrap();
        let tau = p.crossing(k).unwrap();
        let (lam, eta) = (p.lambda, p.eta);
        let co = [
            a * a - eta - lam * lam,
            2.0 * (eta + (lam - a) * (lam - a)),
            -a * a * eta,
        ];
        let q = roots(co[0], co[1], co[2]);
        let rmax = match q {
            Roots::Four(x) => x[3],
            Roots::Two(x, _) => x[1],
            Roots::None(..) => f64::NEG_INFINITY,
        };
        let m_ro = mino(&q, ro);
        let (target, rl, rh) = if p.escapes {
            let lo = rmax.min(ro);
            let m_lo = mino(&q, lo);
            if tau <= m_lo - m_ro {
                (m_ro + tau, lo, ro)
            } else {
                (2.0 * m_lo - m_ro - tau, lo, f64::INFINITY)
            }
        } else {
            (m_ro + tau, hole.rp, ro)
        };
        let big = |r: f64| ((r * r + co[0]) * r + co[1]) * r + co[2];
        let eval = |x: f64| {
            let r = 1.0 / x;
            let b = big(r);
            (
                mino(&q, r) - target,
                if b > 0.0 { r * r / b.sqrt() } else { f64::NAN },
            )
        };
        let (xl, xh) = (if rh.is_finite() { 1.0 / rh } else { 0.0 }, 1.0 / rl);
        let mut x0 = target.max(xl).min(xh);
        if x0 <= xl || x0 >= xh {
            x0 = 0.5 * (xl + xh);
        }
        for (j, m) in Method::ALL.into_iter().enumerate() {
            let mut n = 0;
            let xl2 = if xl == 0.0 && !m.uses_slope() {
                1e-3 * target
            } else {
                xl
            };
            let r = 1.0
                / solve(
                    m,
                    |x| {
                        n += 1;
                        eval(x)
                    },
                    xl2,
                    xh,
                    x0,
                );
            tl[j].evals.push(n);
            tl[j].errs.push((r / truth - 1.0).abs());
            if !((r / truth - 1.0).abs() < 1e-6) {
                tl[j].wrong += 1;
            }
        }
        let r = r_closed(&q, target);
        let (f, dd) = eval(1.0 / r);
        let r = 1.0 / (1.0 / r - f / dd);
        let j = Method::ALL.len();
        tl[j].evals.push(3);
        tl[j].errs.push((r / truth - 1.0).abs());
        if !((r / truth - 1.0).abs() < 1e-6) {
            tl[j].wrong += 1;
        }
    }
    for (m, t) in Method::ALL
        .iter()
        .map(|m| m.name())
        .chain(["Closed form, then one Newton step"])
        .zip(&tl)
    {
        out.push(row(
            "kerr disc crossing",
            "six recorded failures",
            &m.replace(',', ";"),
            t,
        ));
    }
}

fn main() {
    std::fs::create_dir_all("results").unwrap();
    let mut out = vec![
        "case,parameter,method,mean evals,p99.9,max,wrong,cases,median error,worst error"
            .to_string(),
    ];
    kepler(&mut out);
    universal(&mut out);
    disc(&mut out);
    recorded(&mut out);
    images(&mut out);
    circular(&mut out);
    std::fs::write("results/roots_orbit.csv", out.join("\n") + "\n").unwrap();
    println!("{}", out.join("\n"));
}
