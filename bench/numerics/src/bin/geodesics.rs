//! Light and test bodies in GRKit's metrics: a bound Kerr orbit over 1000 radial periods (Mino form and Boyer-Lindquist
//! Hamiltonian form), rays that graze the photon sphere, a photon falling to the horizon in two charts, and rays
//! through the renderer's binary metric.
use grkit_methods::binary::SuperposedKerrSchild;
use grkit_metric::metric::{metric_derivatives, Metric};
use grkit_metric::{KerrNewman, KerrSchild};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::ORBIT;
use grkit_prec::real::Real as PReal;
use grkit_prec::{Ball, Scalar};
use numerics_bench::ode::*;
use numerics_bench::real::*;
use numerics_bench::tableaux::*;
use std::fmt::Write as _;

struct Row {
    case: String,
    method: String,
    set: String,
    evals: f64,
    err: f64,
    trunc: f64,
    c1: f64,
    c2: f64,
    extra: f64,
}
fn csv(v: &[Row]) -> String {
    let mut s = String::from("case,method,setting,evals,error,truncation,drift1,drift2,extra\n");
    for r in v {
        writeln!(
            s,
            "{},{},{},{:.1},{:.3e},{:.3e},{:.3e},{:.3e},{:.3e}",
            r.case,
            r.method.replace(',', "-"),
            r.set,
            r.evals,
            r.err,
            r.trunc,
            r.c1,
            r.c2,
            r.extra
        )
        .unwrap();
    }
    s
}
fn dd(b: &Ball<8>) -> Dd {
    let hi = b.to_f64();
    let lo = Scalar::sub(b, &<Ball<8> as Scalar>::from_f64(hi)).to_f64();
    Dd::new(hi, lo)
}

// ---------------------------------------------------------------- Kerr orbit in Mino time

/// `[r, z, t, φ, pr, pz]`, second-order form (GRKit's `problems.rs`), generic.
fn mino<T: Real>(y: &[T; 6]) -> [T; 6] {
    let c = T::cst;
    let (a, e, l, q) = (c(ORBIT.a), c(ORBIT.e), c(ORBIT.l), c(ORBIT.q));
    let a2 = a * a;
    let lae = l - a * e;
    let zq = a2 * (c(1.0) - e * e);
    let zc = q + l * l + zq;
    let (r, z) = (y[0], y[1]);
    let r2 = r * r;
    let p = e * (r2 + a2) - a * l;
    let d = r2 - c(2.0) * r + a2;
    let k = r2 + lae * lae + q;
    let s2 = c(1.0) - z * z;
    let pd = p / d;
    [
        y[4],
        y[5],
        (r2 + a2) * pd - a2 * e * s2 + a * l,
        a * pd - a * e + l / s2,
        c(2.0) * e * r * p - (r - c(1.0)) * k - r * d,
        c(2.0) * zq * z * z * z - zc * z,
    ]
}
/// `pr² − R` and `pz² − Z`, relative to R's and Z's sizes on the orbit.
fn mino_drift(y: &[f64; 6]) -> (f64, f64) {
    let c = |x: f64| Dd::cst(x);
    let (a, e, l, q) = (c(ORBIT.a), c(ORBIT.e), c(ORBIT.l), c(ORBIT.q));
    let (r, z, pr, pz) = (c(y[0]), c(y[1]), c(y[4]), c(y[5]));
    let a2 = a * a;
    let lae = l - a * e;
    let zq = a2 * (c(1.0) - e * e);
    let zc = q + l * l + zq;
    let r2 = r * r;
    let p = e * (r2 + a2) - a * l;
    let d = r2 - c(2.0) * r + a2;
    let k = r2 + lae * lae + q;
    let rr = p * p - d * k;
    let zz = q - z * z * zc + zq * z * z * z * z;
    // max of R on the orbit is about 24; Z(0) = Q
    (
        (pr * pr - rr).val().abs() / 24.0,
        (pz * pz - zz).val().abs() / ORBIT.q,
    )
}
/// Position error: the distance between event and truth at the same Mino time, over r.
fn pos_err(r: f64, z: f64, phi: f64, tr: &[Dd; 4]) -> f64 {
    let dr = (Dd::cst(r) - tr[0]).val() / tr[0].val();
    let th = (1.0 - z * z).sqrt();
    let dth = (Dd::cst(z) - tr[1]).val() / th;
    let dp = (Dd::cst(phi) - tr[3]).val();
    let dp = dp - (dp / std::f64::consts::TAU).round() * std::f64::consts::TAU;
    (dr * dr + dth * dth + (th * dp).powi(2)).sqrt()
}

fn kerr_mino(periods: f64) -> Vec<Row> {
    let cf = KerrCf::<Ball<8>>::new(&ORBIT);
    let l0 = <Ball<8> as Scalar>::from_f64(0.5);
    let end = periods * 2.721_759_519_192_09;
    let s0 = cf.at(&l0);
    let l1 = Scalar::add(&l0, &<Ball<8> as Scalar>::from_f64(end));
    let s1 = cf.at(&l1);
    // the start in double-double: positions from the closed form; momenta from the potentials (outward and upward at λ = 0.5)
    let p: [Dd; 4] = core::array::from_fn(|i| dd(&s0[i]));
    let y0: [Dd; 6] = {
        // central differences of the closed form fix the signs only
        let h = <Ball<8> as Scalar>::from_f64(1e-6);
        let sp = cf.at(&Scalar::add(&l0, &h));
        let sg = |i: usize| {
            if Scalar::sub(&sp[i], &s0[i]).to_f64() > 0.0 {
                1.0
            } else {
                -1.0
            }
        };
        let c = Dd::cst;
        let (a, e, l, q) = (c(ORBIT.a), c(ORBIT.e), c(ORBIT.l), c(ORBIT.q));
        let a2 = a * a;
        let lae = l - a * e;
        let zq = a2 * (c(1.0) - e * e);
        let zc = q + l * l + zq;
        let r2 = p[0] * p[0];
        let pp = e * (r2 + a2) - a * l;
        let rr = pp * pp - (r2 - c(2.0) * p[0] + a2) * (r2 + lae * lae + q);
        let z2 = p[1] * p[1];
        let zz = q - z2 * zc + zq * z2 * z2;
        [
            p[0],
            p[1],
            p[2],
            p[3],
            rr.sqrt() * c(sg(0)),
            zz.sqrt() * c(sg(1)),
        ]
    };
    let truth: [Dd; 4] = core::array::from_fn(|i| dd(&s1[i]));
    let y = y0.map(|v| v.hi);
    let case = format!("Kerr orbit in Mino time; {periods} radial periods");
    let mut out = vec![];
    let mut push = |m: &str, set: String, r: Run<f64, 6>, d: Option<[Dd; 6]>| {
        let (c1, c2) = mino_drift(&r.y);
        let err = pos_err(r.y[0], r.y[1], r.y[3], &truth);
        let trunc = d
            .map(|d| {
                let e = |a: Dd, b: Dd| (a - b).val();
                let th2 = 1.0 - d[1].val().powi(2);
                ((e(d[0], truth[0]) / d[0].val()).powi(2)
                    + e(d[1], truth[1]).powi(2) / th2
                    + th2 * e(d[3], truth[3]).powi(2))
                .sqrt()
            })
            .unwrap_or(f64::NAN);
        let dt = (Dd::cst(r.y[2]) - truth[2]).val().abs() / truth[2].val();
        out.push(Row {
            case: case.clone(),
            method: m.into(),
            set,
            evals: r.evals as f64,
            err,
            trunc,
            c1,
            c2,
            extra: dt,
        });
    };
    // RK4 as the kit's own benchmark uses it, h = 2^-k
    for k in [4, 5, 6, 7, 8] {
        let n = (end * (1u64 << k) as f64).round() as usize;
        let h = end / n as f64;
        fn rk4<T: Real>(y0: [T; 6], h: f64, n: usize) -> [T; 6] {
            let mut y = y0;
            let hh = T::cst(h);
            let half = T::cst(0.5);
            let sixth = hh / T::cst(6.0);
            for _ in 0..n {
                let ax = |y: &[T; 6], k: &[T; 6], s: T| -> [T; 6] {
                    core::array::from_fn(|i| y[i] + k[i] * s)
                };
                let k1 = mino(&y);
                let k2 = mino(&ax(&y, &k1, hh * half));
                let k3 = mino(&ax(&y, &k2, hh * half));
                let k4 = mino(&ax(&y, &k3, hh));
                y = core::array::from_fn(|i| {
                    y[i] + sixth * (k1[i] + T::cst(2.0) * (k2[i] + k3[i]) + k4[i])
                });
            }
            y
        }
        push(
            "Classical RK4",
            format!("h=2^-{k}"),
            Run {
                y: rk4(y, h, n),
                t: end,
                evals: 4 * n as u64,
                steps: n as u64,
                ok: true,
                hs: vec![],
            },
            Some(rk4(y0, h, n)),
        );
    }
    for tol in [1e-5, 1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
        for tb in [&DP54, &DOP853, &VERN9] {
            let r = adaptive(tb, mino, y, end, Opts::tol(tol), |_| false, |_, _| {});
            let d = replay(tb, mino, y0, &r.hs);
            push(tb.name, format!("rtol {tol:e}"), r, Some(d));
        }
        let mut b = Midpoint::new(mino::<f64>);
        let r = gbs(
            &mut b,
            y,
            end,
            Opts::tol(tol),
            12,
            |_, s| s,
            |_| false,
            |_, _| {},
        );
        push("Bulirsch-Stoer", format!("rtol {tol:e}"), r, None);
    }
    for (s, hs) in [
        (4, vec![0.4, 0.2, 0.1, 0.05]),
        (6, vec![0.8, 0.4, 0.2, 0.1]),
    ] {
        let g = Gauss::<f64>::new(s);
        let gd = Gauss::<Dd>::new(s);
        for h in hs {
            let n = (end / h).round() as usize;
            let r = g.run(mino, y, end / n as f64, n, 1e-15);
            let d = gd.run(mino, y0, end / n as f64, n, 1e-26);
            push(
                &format!("Gauss-Legendre {} (implicit)", 2 * s),
                format!("h={h}"),
                r,
                Some(d.y),
            );
        }
    }
    // Symplectic: (r, pr) and (z, pz) are separable, T = p²/2; t and φ are quadratures carried by the kick.
    let kick = |y: &[f64; 6]| {
        let k = mino(y);
        [k[0], k[1], k[2], k[3], k[4], k[5]]
    };
    let _ = kick;
    for sp in splits()
        .into_iter()
        .chain(compositions().into_iter().map(|c| {
            let (a, b) = as_split(&c.w);
            Split {
                name: c.name,
                order: c.order,
                a,
                b,
            }
        }))
    {
        if !(sp.name.starts_with("Leapfrog")
            || sp.name.starts_with("Yoshida 4")
            || sp.name.starts_with("Blanes-Moan 6")
            || sp.name.starts_with("Kahan-Li 8"))
        {
            continue;
        }
        let st = sp.b.iter().filter(|x| **x != 0.0).count() as f64;
        for per in [50.0, 100.0, 200.0, 400.0, 1000.0] {
            let n = (per * periods / st).ceil() as usize;
            let h = end / n as f64;
            fn go<T: Real>(a: &[f64], b: &[f64], mut y: [T; 6], h: f64, n: usize) -> [T; 6] {
                let hh = T::cst(h);
                for _ in 0..n {
                    for i in 0..a.len().max(b.len()) {
                        if let Some(&bi) = b.get(i) {
                            if bi != 0.0 {
                                let k = mino(&y);
                                let s = hh * T::cst(bi);
                                for j in 2..6 {
                                    y[j] = y[j] + s * k[j];
                                }
                            }
                        }
                        if let Some(&ai) = a.get(i) {
                            if ai != 0.0 {
                                let s = hh * T::cst(ai);
                                y[0] = y[0] + s * y[4];
                                y[1] = y[1] + s * y[5];
                            }
                        }
                    }
                }
                y
            }
            // the split tables here start with a drift when a is the longer list, else with a kick
            let (a, b) = if sp.a.len() > sp.b.len() {
                let mut b = vec![0.0];
                b.extend(&sp.b);
                (sp.a.clone(), b)
            } else {
                (sp.a.clone(), sp.b.clone())
            };
            let r = go(&a, &b, y, h, n);
            let d = go(&a, &b, y0, h, n);
            push(
                sp.name,
                format!("{per} evals/period"),
                Run {
                    y: r,
                    t: end,
                    evals: n as f64 as u64 * st as u64,
                    steps: n as u64,
                    ok: true,
                    hs: vec![],
                },
                Some(d),
            );
        }
    }
    // the closed form itself in f64
    let cf64 = KerrCf::<f64>::new(&ORBIT);
    let s = cf64.at(&(0.5 + end));
    let err = pos_err(s[0], s[1], s[3], &truth);
    let dt = (Dd::cst(s[2]) - truth[2]).val().abs() / truth[2].val();
    out.push(Row {
        case,
        method: "Closed form (GRKit kerr_cf) in f64".into(),
        set: "one call".into(),
        evals: 1.0,
        err,
        trunc: 0.0,
        c1: 0.0,
        c2: 0.0,
        extra: dt,
    });
    let _ = <Ball<8> as PReal>::pi;
    out
}

// ---------------------------------------------------------------- the Hamiltonian form in any metric

fn geo<M: Metric, T: Real>(m: &M, y: &[T; 8]) -> [T; 8] {
    let x = [y[0], y[1], y[2], y[3]];
    let gi = m.inverse_components(&x);
    let dg = metric_derivatives(m, &x);
    let mut u = [T::cst(0.0); 4];
    for a in 0..4 {
        for b in 0..4 {
            u[a] = u[a] + gi[a][b] * y[4 + b];
        }
    }
    let mut o = [T::cst(0.0); 8];
    o[..4].copy_from_slice(&u);
    for mu in 0..4 {
        let mut s = T::cst(0.0);
        for a in 0..4 {
            for b in 0..4 {
                s = s + dg[mu][a][b] * u[a] * u[b];
            }
        }
        o[4 + mu] = T::cst(0.5) * s;
    }
    o
}

fn kerr_bl(periods: f64) -> Vec<Row> {
    let cf = KerrCf::<Ball<8>>::new(&ORBIT);
    let b8 = |x: f64| <Ball<8> as Scalar>::from_f64(x);
    let l0 = 0.5;
    let s0 = cf.at(&b8(l0));
    let sp = cf.at(&b8(l0 + 1e-6));
    let m = KerrNewman::kerr(1.0, ORBIT.a);
    let [r, z, t, phi]: [f64; 4] = core::array::from_fn(|i| s0[i].to_f64());
    // p_r = ±√R/Δ, p_θ = ∓√Θ with Θ = Z/(1 − z²)
    let (a, e, l, q) = (ORBIT.a, ORBIT.e, ORBIT.l, ORBIT.q);
    let mp = |x: f64| rug::Float::with_val(200, x);
    let rd = s0[0].to_f64();
    let _ = rd;
    let rr = {
        let c = Dd::cst;
        let r = dd(&s0[0]);
        let r2 = r * r;
        let p = c(e) * (r2 + c(a) * c(a)) - c(a) * c(l);
        let d = r2 - c(2.0) * r + c(a) * c(a);
        let k = r2 + (c(l) - c(a) * c(e)) * (c(l) - c(a) * c(e)) + c(q);
        ((p * p - d * k).sqrt() / d).val()
    };
    let zz = {
        let c = Dd::cst;
        let z = dd(&s0[1]);
        let z2 = z * z;
        let zq = c(a) * c(a) * (c(1.0) - c(e) * c(e));
        let zc = c(q) + c(l) * c(l) + zq;
        ((c(q) - z2 * zc + zq * z2 * z2) / (c(1.0) - z2))
            .sqrt()
            .val()
    };
    let sg = |i: usize| {
        if Scalar::sub(&sp[i], &s0[i]).to_f64() > 0.0 {
            1.0
        } else {
            -1.0
        }
    };
    let theta = mp(z).acos().to_f64();
    let y0 = [t, r, theta, phi, -e, rr * sg(0), -zz * sg(1), l];
    let tau_end = periods * 176.0; // proper time; about one radial period each
    let case =
        format!("Kerr orbit in Boyer-Lindquist (8 components); about {periods} radial periods");
    let mut out = vec![];
    let q0 = m.carter(&[t, r, theta, phi], &[y0[4], y0[5], y0[6], y0[7]]);
    let rate = {
        // mean dt/dλ
        cf.mean_dt_dlambda().to_f64()
    };
    let mut push = |me: &str, set: String, r: Run<f64, 8>| {
        // truth: the closed form at the same coordinate time, λ by secant on t(λ)
        let tt = r.y[0];
        let mut x0 = l0 + (tt - t) / rate;
        let f = |x: f64, dx: f64| {
            let l = Scalar::add(&b8(x), &b8(dx));
            let s = cf.at(&l);
            (Scalar::sub(&s[2], &b8(tt)).to_f64(), s)
        };
        let mut dx = 0.0;
        let (mut g, mut s) = f(x0, 0.0);
        for _ in 0..12 {
            // slope from the equations of motion
            let c = [s[0].to_f64(), s[1].to_f64(), 0.0, 0.0, 0.0, 0.0];
            let slope = mino(&c)[2];
            let d = -g / slope;
            if d.abs() > 1e-6 {
                x0 += dx + d;
                dx = 0.0
            } else {
                dx += d
            }
            let v = f(x0, dx);
            g = v.0;
            s = v.1;
            if g.abs() < 1e-22 * tt {
                break;
            }
        }
        let truth: [Dd; 4] = core::array::from_fn(|i| dd(&s[i]));
        let zf = mp(r.y[2]).cos().to_f64();
        let err = pos_err(r.y[1], zf, r.y[3], &truth);
        let x = [r.y[0], r.y[1], r.y[2], r.y[3]];
        let p = [r.y[4], r.y[5], r.y[6], r.y[7]];
        let c1 = (grkit_metric::metric::norm_covector(&m, &x, &p) + 1.0).abs();
        let c2 = (m.carter(&x, &p) - q0).abs() / q0;
        out.push(Row {
            case: case.clone(),
            method: me.into(),
            set,
            evals: r.evals as f64,
            err,
            trunc: f64::NAN,
            c1,
            c2,
            extra: r.steps as f64,
        });
    };
    let f = |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(&m, y);
    for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
        for tb in [&DP54, &DOP853, &VERN9] {
            push(
                tb.name,
                format!("rtol {tol:e}"),
                adaptive(tb, f, y0, tau_end, Opts::tol(tol), |_| false, |_, _| {}),
            );
        }
        let mut b = Midpoint::new(f);
        push(
            "Bulirsch-Stoer",
            format!("rtol {tol:e}"),
            gbs(
                &mut b,
                y0,
                tau_end,
                Opts::tol(tol),
                12,
                |_, s| s,
                |_| false,
                |_, _| {},
            ),
        );
    }
    for (s, hs) in [(4, [24.0, 12.0, 6.0]), (6, [32.0, 16.0, 8.0])] {
        let g = Gauss::<f64>::new(s);
        for h in hs {
            let n = (tau_end / h).round() as usize;
            push(
                &format!("Gauss-Legendre {} (implicit)", 2 * s),
                format!("h={h}"),
                g.run(f, y0, tau_end / n as f64, n, 1e-14),
            );
        }
    }
    out
}

// ---------------------------------------------------------------- rays that graze the photon sphere (Schwarzschild, M = 1)

fn photon_sphere() -> Vec<Row> {
    let bc = 27f64.sqrt();
    let hole = grkit_schwarzschild::Schwarzschild::new(1.0);
    let mut out = vec![];
    for k in [2, 6, 10] {
        let b = bc * (1.0 + 10f64.powi(-k));
        let case = format!("ray at b = b_c(1+1e-{k})");
        fn start<T: Real>(b: f64) -> [T; 2] {
            let u = T::cst(1.0 / 1024.0);
            let ib = T::cst(1.0) / T::cst(b);
            [u, (ib * ib - u * u + T::cst(2.0) * u * u * u).sqrt()]
        }
        fn binet<T: Real>(y: &[T; 2]) -> [T; 2] {
            [y[1], T::cst(3.0) * y[0] * y[0] - y[0]]
        }
        // how far the ray sweeps, r = 1024 in and out: the kit's closed form, and the integration itself in double-double
        let exact = 2.0 * hole.sweep_from_periapsis(b, 1024.0);
        let end = exact - 0.05; // stop short of the far end, u about 0.0098 (r about 100)
        let mut o = Opts::tol(1e-24);
        o.atol = 1e-27;
        let mut m = Midpoint::new(binet::<Dd>);
        let rf = gbs(
            &mut m,
            start::<Dd>(b),
            end,
            o,
            16,
            |_, s| s,
            |_| false,
            |_, _| {},
        );
        let mut o = Opts::tol(1e-20);
        o.atol = 1e-22;
        let rf2 = adaptive(
            &DOP853,
            binet::<Dd>,
            start::<Dd>(b),
            end,
            o,
            |_| false,
            |_, _| {},
        );
        // the angle error is −δu/u′
        let ang = |y: &[f64; 2]| ((Dd::cst(y[0]) - rf.y[0]) / rf.y[1]).val().abs();
        // independent check: from u at the end back out to 1/1024, the rest of the sweep is asin-like; use the kit's closed form
        let rest = hole.sweep_from_periapsis(b, 1024.0)
            + hole.sweep_from_periapsis(b, 1.0 / rf.y[0].val());
        eprintln!("{case}: sweep {exact:.6} rad; references differ by {:.1e} rad; closed form at the end point differs by {:.1e} rad", ((rf2.y[0] - rf.y[0]) / rf.y[1]).val().abs(), (rest - end).abs());
        out.push(Row {
            case: case.clone(),
            method: "Closed form (GRKit sweep)".into(),
            set: "one call".into(),
            evals: 1.0,
            err: (rest - end).abs(),
            trunc: f64::NAN,
            c1: 0.0,
            c2: 0.0,
            extra: f64::NAN,
        });
        let y0 = start::<f64>(b);
        let y0d = start::<Dd>(b);
        let mut push = |m: &str, set: String, y: [f64; 2], ev: u64, d: Option<[Dd; 2]>| {
            let v = y[1] * y[1] + y[0] * y[0] - 2.0 * y[0].powi(3);
            out.push(Row {
                case: case.clone(),
                method: m.into(),
                set,
                evals: ev as f64,
                err: ang(&y),
                trunc: d
                    .map(|d| ((d[0] - rf.y[0]) / rf.y[1]).val().abs())
                    .unwrap_or(f64::NAN),
                c1: (v * b * b - 1.0).abs(),
                c2: 0.0,
                extra: f64::NAN,
            });
        };
        for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14, 1e-15] {
            for tb in [&DP54, &DOP853, &VERN9] {
                let r = adaptive(tb, binet, y0, end, Opts::tol(tol), |_| false, |_, _| {});
                let d = replay(tb, binet, y0d, &r.hs);
                push(tb.name, format!("rtol {tol:e}"), r.y, r.evals, Some(d));
            }
            let mut m = Midpoint::new(binet::<f64>);
            let r = gbs(
                &mut m,
                y0,
                end,
                Opts::tol(tol),
                12,
                |_, s| s,
                |_| false,
                |_, _| {},
            );
            push(
                "Bulirsch-Stoer",
                format!("rtol {tol:e}"),
                r.y,
                r.evals,
                None,
            );
        }
        for h in [0.4, 0.2, 0.1] {
            let n = (end / h).round() as usize;
            let r = Gauss::<f64>::new(6).run(binet, y0, end / n as f64, n, 1e-15);
            let d = Gauss::<Dd>::new(6).run(binet, y0d, end / n as f64, n, 1e-26);
            push(
                "Gauss-Legendre 12 (implicit)",
                format!("h={h}"),
                r.y,
                r.evals,
                Some(d.y),
            );
        }
        for sp in splits() {
            if !sp.name.starts_with("Blanes-Moan 6") {
                continue;
            }
            let st = sp.b.iter().filter(|x| **x != 0.0).count() as f64;
            for ev in [100.0, 300.0, 1000.0, 3000.0] {
                let n = (ev / st).ceil() as usize;
                let acc = |y: &[f64; 2]| binet(y);
                let r = split_run(&sp.a, &sp.b, acc, y0, end / n as f64, n, false, |_| {});
                push(sp.name, format!("{ev} evals"), r.y, r.evals, None);
            }
        }
        // the same ray in the 8-component form: turn φ into the stopping condition is not possible at fixed λ, so the
        // error is that of u at the φ reached, through the closed form
        let m8 = KerrNewman::kerr(1.0, 0.0);
        let r0 = 1024.0;
        let x = [0.0, r0, std::f64::consts::FRAC_PI_2, 0.0];
        let p =
            grkit_metric::metric::complete_momentum(&m8, &x, &[-1.0, 0.0, 0.0, b], 1, 0.0, -1.0);
        let y8 = [0.0, r0, x[2], 0.0, -1.0, p[1], 0.0, b];
        for tol in [1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
            for tb in [&DP54, &DOP853, &VERN9] {
                let f = |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(&m8, y);
                let r = adaptive(
                    tb,
                    f,
                    y8,
                    1e9,
                    Opts::tol(tol),
                    |y| y[1] > 100.0 && y[5] > 0.0,
                    |_, _| {},
                );
                // the angle swept to the radius reached, by the closed form
                let ex = hole.sweep_from_periapsis(b, r0) + hole.sweep_from_periapsis(b, r.y[1]);
                let nrm = grkit_metric::metric::norm_covector(
                    &m8,
                    &[r.y[0], r.y[1], r.y[2], r.y[3]],
                    &[r.y[4], r.y[5], r.y[6], r.y[7]],
                )
                .abs();
                out.push(Row {
                    case: format!("{case}; 8 components"),
                    method: tb.name.into(),
                    set: format!("rtol {tol:e}"),
                    evals: r.evals as f64,
                    err: (r.y[3] - ex).abs(),
                    trunc: f64::NAN,
                    c1: nrm,
                    c2: 0.0,
                    extra: r.y[1],
                });
            }
        }
    }
    out
}

// ---------------------------------------------------------------- a photon falling to the horizon, two charts

fn horizon() -> Vec<Row> {
    let mut out = vec![];
    let a = 0.9;
    let (kn, ks) = (KerrNewman::kerr(1.0, a), KerrSchild::kerr(1.0, a));
    let rp = 1.0 + (1.0f64 - a * a).sqrt();
    // E = 1, L = 1, Q = 0 in the equatorial plane, ingoing from r = 10
    let r0 = 10.0;
    let x = [0.0, r0, std::f64::consts::FRAC_PI_2, 0.0];
    let l = 1.0;
    let p = grkit_metric::metric::complete_momentum(&kn, &x, &[-1.0, 0.0, 0.0, l], 1, 0.0, -1.0);
    let y_bl = [0.0, r0, x[2], 0.0, -1.0, p[1], 0.0, l];
    // Kerr-Schild start with the same constants: x + iy = (r + ia) e^{iφ}; take φ = 0. p_μ from E, L, p_r(KS):
    // solve p_r for the ingoing root of the same null condition, by completing p_x with p_y tied to L.
    let pos = [0.0, r0, a, 0.0];
    let y_ks = {
        // unknown (px, py): L = x p_y − y p_x = l; null. Solve the quadratic by secant on px.
        let f = |px: f64| {
            let py = (l + pos[2] * px) / pos[1];
            grkit_metric::metric::norm_covector(&ks, &pos, &[-1.0, px, py, 0.0])
        };
        // ingoing root: the more negative px. g(px) = A px² + B px + C from three samples.
        let (f0, fp, fm) = (f(0.0), f(1.0), f(-1.0));
        let (aa, bb, cc) = ((fp + fm) / 2.0 - f0, (fp - fm) / 2.0, f0);
        let d = (bb * bb - 4.0 * aa * cc).sqrt();
        let px = ((-bb - d) / (2.0 * aa)).min((-bb + d) / (2.0 * aa));
        [
            0.0,
            pos[1],
            pos[2],
            0.0,
            -1.0,
            px,
            (l + pos[2] * px) / pos[1],
            0.0,
        ]
    };
    // truth: affine time from r0 down to r, ∫ dr r²/√R with R = r⁴ + (a² − l²) r² + 2 (l − a)² r, by tanh-sinh at 200 bits
    let lam = |r1: &rug::Float| -> rug::Float {
        let pr = 200;
        let m = |x: f64| rug::Float::with_val(pr, x);
        let f = |r: &rug::Float| -> rug::Float {
            let r2 = rug::Float::with_val(pr, r * r);
            let c1 = m(a) * m(a) - m(l) * m(l);
            let la = m(l) - m(a);
            let c2: rug::Float = m(2.0) * la.clone() * la;
            let q: rug::Float = r2.clone() * &r2 + c1 * &r2 + c2 * r;
            r2 / q.sqrt()
        };
        // Gauss-Legendre on panels: the integrand is analytic on [r+, 10]
        let g = grkit_num_free_gl(40);
        let mut s = m(0.0);
        let n = 24;
        let len: rug::Float = m(r0) - r1;
        for i in 0..n {
            let lo: rug::Float = r1.clone() + len.clone() * i / n;
            let h: rug::Float = len.clone() / n;
            for (x, w) in &g {
                let r: rug::Float = lo.clone() + rug::Float::with_val(pr, &h * x);
                s += f(&r) * w * &h;
            }
        }
        s
    };
    for k in [4, 12, 20, 30] {
        let r1 = rp + 2f64.powi(-k);
        let end = lam(&rug::Float::with_val(200, r1)).to_f64();
        for (chart, y0, ks_) in [
            ("Boyer-Lindquist", y_bl, false),
            ("Kerr-Schild", y_ks, true),
        ] {
            for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-14] {
                for tb in [&DP54, &DOP853, &VERN9] {
                    let mut o = Opts::tol(tol);
                    o.max_steps = 200_000;
                    let r = if ks_ {
                        adaptive(
                            tb,
                            |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(&ks, y),
                            y0,
                            end,
                            o,
                            |_| false,
                            |_, _| {},
                        )
                    } else {
                        adaptive(
                            tb,
                            |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(&kn, y),
                            y0,
                            end,
                            o,
                            |_| false,
                            |_, _| {},
                        )
                    };
                    let rr = if ks_ {
                        let q = r.y[1] * r.y[1] + r.y[2] * r.y[2];
                        (q - a * a).sqrt()
                    } else {
                        r.y[1]
                    };
                    let m = |x: [f64; 4], p: [f64; 4]| {
                        if ks_ {
                            grkit_metric::metric::norm_covector(&ks, &x, &p)
                        } else {
                            grkit_metric::metric::norm_covector(&kn, &x, &p)
                        }
                    };
                    let nrm = m(
                        [r.y[0], r.y[1], r.y[2], r.y[3]],
                        [r.y[4], r.y[5], r.y[6], r.y[7]],
                    )
                    .abs();
                    out.push(Row {
                        case: format!("photon to r+ + 2^-{k}"),
                        method: format!("{} in {chart}", tb.name),
                        set: format!("rtol {tol:e}{}", if r.ok { "" } else { " did not finish" }),
                        evals: r.evals as f64,
                        err: if r.ok { (rr - r1).abs() } else { f64::NAN },
                        trunc: f64::NAN,
                        c1: nrm,
                        c2: 0.0,
                        extra: r.steps as f64,
                    });
                }
            }
        }
    }
    out
}
/// Gauss-Legendre nodes and weights on [0, 1] at 200 bits.
fn grkit_num_free_gl(n: usize) -> Vec<(rug::Float, rug::Float)> {
    let p = 220;
    let m = |x: f64| rug::Float::with_val(p, x);
    (0..n)
        .map(|i| {
            let mut x = m((std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos());
            let mut dp = m(0.0);
            for _ in 0..9 {
                let (mut p0, mut p1) = (m(1.0), x.clone());
                for k in 2..=n {
                    let t: rug::Float = (rug::Float::with_val(p, &x * &p1) * (2 * k - 1) as u32
                        - rug::Float::with_val(p, &p0 * (k - 1) as u32))
                        / k as u32;
                    p0 = p1;
                    p1 = t;
                }
                let x2 = rug::Float::with_val(p, &x * &x) - 1u32;
                dp = (rug::Float::with_val(p, &x * &p1) - &p0) * n as u32 / x2;
                x -= rug::Float::with_val(p, &p1 / &dp);
            }
            let x2: rug::Float = 1u32 - rug::Float::with_val(p, &x * &x);
            let w: rug::Float = 1u32 / (x2 * rug::Float::with_val(p, &dp * &dp));
            ((x + 1u32) / 2u32, w)
        })
        .collect()
}

// ---------------------------------------------------------------- the merger renderer's rays

fn merger() -> Vec<Row> {
    let m = SuperposedKerrSchild::kepler_pair(0.5, 0.35, 0.5, 0.35, 12.0, 0.6);
    let far = 40.0;
    let end = 80.0;
    let mut starts = vec![];
    for i in 0..13 {
        for j in 0..5 {
            let (y, z) = (-15.0 + 2.5 * i as f64, 0.3 + 2.4 * j as f64);
            let x0 = [0.0, -far, y, z];
            let g = m.components(&x0);
            let disc = libm::sqrt(g[0][1] * g[0][1] - g[0][0] * g[1][1]);
            let w = (g[0][1] + disc) / -g[0][0];
            let p = grkit_metric::metric::lower(&m, &x0, &[w, 1.0, 0.0, 0.0]);
            starts.push([x0[0], x0[1], x0[2], x0[3], p[0], p[1], p[2], p[3]]);
        }
    }
    let f = |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(&m, y);
    let caught = |y: &[f64; 8]| m.inside_a_hole(&[y[0], y[1], y[2], y[3]]);
    // references in double-double, for the rays that escape
    let refs: Vec<Option<[Dd; 8]>> = {
        let ch: Vec<_> = starts
            .chunks(starts.len().div_ceil(4))
            .map(|c| c.to_vec())
            .collect();
        std::thread::scope(|sc| {
            let hs: Vec<_> = ch
                .iter()
                .map(|c| {
                    let m = &m;
                    sc.spawn(move || {
                        c.iter()
                            .map(|y0| {
                                let mut o = Opts::tol(1e-10);
                                o.h0 = 0.5;
                                o.h_max = 20.0;
                                let t = adaptive(
                                    &DOP853,
                                    |y: &[f64; 8]| grkit_metric::metric::geodesic_rhs_jet(m, y),
                                    *y0,
                                    end,
                                    o,
                                    |y| m.inside_a_hole(&[y[0], y[1], y[2], y[3]]),
                                    |_, _| {},
                                );
                                if !t.ok || t.t < end * 0.999 {
                                    return None;
                                }
                                let mut o = Opts::tol(1e-17);
                                o.atol = 1e-19;
                                o.h0 = 0.5;
                                o.h_max = 20.0;
                                Some(
                                    adaptive(
                                        &VERN9,
                                        |y: &[Dd; 8]| geo(m, y),
                                        y0.map(Dd::cst),
                                        end,
                                        o,
                                        |_| false,
                                        |_, _| {},
                                    )
                                    .y,
                                )
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        })
    };
    let n_ref = refs.iter().flatten().count();
    eprintln!("merger: {n_ref} of {} rays escape", starts.len());
    let mut out = vec![];
    let mut fixed = |name: &str, tol: f64, run: &dyn Fn(&[f64; 8], Opts) -> Run<f64, 8>| {
        let mut o = Opts::tol(tol);
        o.h0 = 0.5;
        o.h_max = 20.0;
        let (mut ev, mut es, mut flips) = (0u64, vec![], 0);
        for (y0, rf) in starts.iter().zip(&refs) {
            let r = run(y0, o);
            let gone = r.ok && r.t >= end * 0.999;
            if gone != rf.is_some() {
                flips += 1;
            }
            ev += r.evals;
            // error of the direction the ray leaves in, which picks the pixel's star
            if let (Some(rf), true) = (rf, gone) {
                let d: f64 = (5..8)
                    .map(|i| (Dd::cst(r.y[i]) - rf[i]).val().powi(2))
                    .sum::<f64>()
                    .sqrt();
                es.push(d);
            }
        }
        es.sort_by(f64::total_cmp);
        out.push(Row {
            case: "rays through a 12 M binary".into(),
            method: name.into(),
            set: format!("rtol {tol:e}"),
            evals: ev as f64 / starts.len() as f64,
            err: es[es.len() * 9 / 10],
            trunc: es[es.len() / 2],
            c1: es[es.len() - 1],
            c2: flips as f64,
            extra: f64::NAN,
        });
    };
    for tol in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12] {
        for tb in [&DP54, &TSIT5, &DOP853, &VERN9] {
            fixed(tb.name, tol, &|y, o| {
                adaptive(tb, f, *y, end, o, caught, |_, _| {})
            });
        }
        fixed("Bulirsch-Stoer", tol, &|y, o| {
            let mut b = Midpoint::new(f);
            gbs(&mut b, *y, end, o, 12, |_, s| s, caught, |_, _| {})
        });
    }
    out
}

fn main() {
    let want: Vec<String> = std::env::args().skip(1).collect();
    let on = |s: &str| want.is_empty() || want.iter().any(|w| w == s);
    let hs: Vec<(&str, fn() -> Vec<Row>)> = vec![
        ("mino", || kerr_mino(1000.0)),
        ("bl", || kerr_bl(200.0)),
        ("sphere", photon_sphere),
        ("horizon", horizon),
        ("merger", merger),
    ];
    for (n, f) in hs {
        if !on(n) {
            continue;
        }
        let rows = f();
        std::fs::write(format!("results/geodesics_{n}.csv"), csv(&rows)).unwrap();
        eprintln!("{n}: {} rows", rows.len());
    }
}
