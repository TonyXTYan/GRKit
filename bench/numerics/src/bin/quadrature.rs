//! Quadrature on the kits' own integrals: light's sweep and travel time near the photon sphere, a captured ray, weak
//! deflection, the Kerr radial azimuth, and a full radial period.
use numerics_bench::quad::*;
use numerics_bench::real::*;
use numerics_bench::util::Rng;
use std::fmt::Write as _;

struct Row {
    case: String,
    method: String,
    set: String,
    evals: f64,
    err: f64,
}

/// exp, sinh and cosh of a double-double through MPFR.
fn dsinh(x: Dd) -> (Dd, Dd) {
    let m = x.to_mp(200);
    (Dd::from_mp(&m.clone().sinh()), Dd::from_mp(&m.cosh()))
}

/// Run every rule on `f` over `[a, b]`; `label` names the variable.
fn rules(
    out: &mut Vec<Row>,
    case: &str,
    label: &str,
    f: &dyn Fn(f64) -> f64,
    a: f64,
    b: f64,
    exact: Dd,
) {
    let e = |v: f64| ((Dd::cst(v) - exact) / exact).val().abs();
    let mut push = |m: &str, s: String, r: (f64, u64)| {
        out.push(Row {
            case: case.into(),
            method: format!("{m}{label}"),
            set: s,
            evals: r.1 as f64,
            err: e(r.0),
        })
    };
    let (g15, g21) = (gk15(), gk21());
    for tol in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14] {
        let mut n = 0u64;
        let v = grkit_num::integrate(
            |x| {
                n += 1;
                f(x)
            },
            a,
            b,
            tol,
        )
        .0;
        push("GK15 (the kit)", format!("rtol {tol:e}"), (v, n));
        push(
            "GK15 with QUADPACK's estimate",
            format!("rtol {tol:e}"),
            g15.adaptive(f, a, b, tol, true),
        );
        push(
            "GK21 with QUADPACK's estimate",
            format!("rtol {tol:e}"),
            g21.adaptive(f, a, b, tol, true),
        );
        push(
            "Tanh-sinh",
            format!("rtol {tol:e}"),
            tanh_sinh(f, a, b, tol),
        );
    }
    for n in [8, 12, 16, 20, 24, 32, 48, 64] {
        push(
            "Gauss-Legendre",
            format!("{n} nodes"),
            Gl::new(n).run(f, a, b),
        );
    }
}

/// The f64 constants of a Schwarzschild ray above b_c (as the kit's `Roots`), taken as exact inputs.
struct Ray {
    b: f64,
    u2: f64,
    au1: f64,
    c32: f64,
}
fn ray(delta: f64) -> Ray {
    let bc = 27f64.sqrt();
    let b = bc * (1.0 + delta);
    let s = libm::asin(libm::sqrt(0.5 * delta / (1.0 + delta)));
    let x = 2.0 * s / 3.0;
    let k = 2.0 * b / libm::sqrt(3.0);
    let rp = k * libm::cos(std::f64::consts::FRAC_PI_3 - x);
    let rneg = k * libm::cos(x);
    Ray {
        b,
        u2: 1.0 / rp,
        au1: 1.0 / rneg,
        c32: 2.0 * b * libm::sin(x) * rneg / (b * b),
    }
}

fn main() {
    let mut out: Vec<Row> = vec![];
    let c = Dd::cst;
    for k in [2, 6, 12] {
        let r = ray(10f64.powi(-k));
        // sweep from periapsis to infinity, in w (the kit's variable)
        let case = format!("sweep to infinity; b = b_c(1+1e-{k})");
        let w1 = r.u2.sqrt();
        let f = |w: f64| {
            let u = r.u2 - w * w;
            2.0 / ((u + r.au1) * (r.c32 + 2.0 * w * w)).sqrt()
        };
        // w = w0 sinh t, w0 = √(c/2): dw/√(c + 2w²) = dt/√2
        let w0 = (r.c32 / 2.0).sqrt();
        let t1 = libm::asinh(w1 / w0);
        let g = |t: f64| {
            let s = libm::sinh(t);
            let u = r.u2 - w0 * w0 * s * s;
            std::f64::consts::SQRT_2 / (u + r.au1).sqrt()
        };
        let w0d = (c(r.c32) * c(0.5)).sqrt();
        let gd = |t: Dd| {
            let (s, _) = dsinh(t);
            let u = c(r.u2) - w0d * w0d * s * s;
            c(2.0).sqrt() / (u + c(r.au1)).sqrt()
        };
        let t1d = Dd::from_mp(&(c(w1) / w0d).to_mp(200).asinh());
        let exact = dd_gl(gd, c(0.0), t1d, 24);
        rules(&mut out, &case, "", &f, 0.0, w1, exact);
        rules(&mut out, &case, "; sinh variable", &g, 0.0, t1, exact);
        let y2 = w1 * w1;
        let _ = y2;
        // travel time from periapsis to twice its radius
        let case = format!("light time to 2 r_p; b = b_c(1+1e-{k})");
        let w1 = (0.5 * r.u2).sqrt();
        let f = |w: f64| {
            let u = r.u2 - w * w;
            2.0 / (r.b * u * u * (1.0 - 2.0 * u) * ((u + r.au1) * (r.c32 + 2.0 * w * w)).sqrt())
        };
        let t1 = libm::asinh(w1 / w0);
        let g = |t: f64| {
            let s = libm::sinh(t);
            let u = r.u2 - w0 * w0 * s * s;
            std::f64::consts::SQRT_2 / (r.b * u * u * (1.0 - 2.0 * u) * (u + r.au1).sqrt())
        };
        let gd = |t: Dd| {
            let (s, _) = dsinh(t);
            let u = c(r.u2) - w0d * w0d * s * s;
            c(2.0).sqrt() / (c(r.b) * u * u * (c(1.0) - c(2.0) * u) * (u + c(r.au1)).sqrt())
        };
        let t1d = Dd::from_mp(&(c(w1) / w0d).to_mp(200).asinh());
        let exact = dd_gl(gd, c(0.0), t1d, 24);
        rules(&mut out, &case, "", &f, 0.0, w1, exact);
        rules(&mut out, &case, "; sinh variable", &g, 0.0, t1, exact);
        // a captured ray just below b_c, from infinity to the horizon: du/√(κ + 2 (u − 1/3)² (u + 1/6))
        let case = format!("captured ray; b = b_c(1-1e-{k})");
        let bc = 27f64.sqrt();
        let b = bc * (1.0 - 10f64.powi(-k));
        let kap = (bc - b) * (bc + b) / (b * b * 27.0);
        let (x0, x1) = (-1.0 / 3.0, 0.5 - 1.0 / 3.0);
        let f = |x: f64| 1.0 / (kap + 2.0 * x * x * (x + 0.5)).sqrt();
        // x = x0 sinh t with κ = x0²
        let q = kap.sqrt();
        let (t0, t1) = (libm::asinh(x0 / q), libm::asinh(x1 / q));
        let g = |t: f64| {
            let x = q * libm::sinh(t);
            ((kap + x * x) / (kap + 2.0 * x * x * (x + 0.5))).sqrt()
        };
        let qd = c(kap).sqrt();
        let gd = |t: Dd| {
            let x = qd * dsinh(t).0;
            ((c(kap) + x * x) / (c(kap) + c(2.0) * x * x * (x + c(0.5)))).sqrt()
        };
        let ash = |x: f64| Dd::from_mp(&(c(x) / qd).to_mp(200).asinh());
        let exact = dd_gl(gd, ash(x0), ash(x1), 60);
        rules(&mut out, &case, "", &f, x0, x1, exact);
        rules(&mut out, &case, "; sinh variable", &g, t0, t1, exact);
    }
    // the kit's weak-field deflection integrand at b = 50 (nothing sharp in it)
    {
        let b: f64 = 50.0;
        let r = ray(b / 27f64.sqrt() - 1.0);
        let u2 = r.u2;
        let f = |w: f64| {
            let u = u2 - w * w;
            let s = u2 * u2 + u2 * u + u * u;
            let q = (u2 + u) - 2.0 * s;
            8.0 * s / (q.sqrt() * (u2 + u).sqrt() * (q.sqrt() + (u2 + u).sqrt()))
        };
        let fd = |w: Dd| {
            let u2 = c(u2);
            let u = u2 - w * w;
            let s = u2 * u2 + u2 * u + u * u;
            let q = (u2 + u) - c(2.0) * s;
            c(8.0) * s / (q.sqrt() * (u2 + u).sqrt() * (q.sqrt() + (u2 + u).sqrt()))
        };
        let exact = dd_gl(fd, c(0.0), c(u2.sqrt()), 8);
        rules(
            &mut out,
            "weak deflection; b = 50",
            "",
            &f,
            0.0,
            u2.sqrt(),
            exact,
        );
    }
    // a full radial period of the bound Kerr orbit: 2 ∫ dr/√R = ∫₀^2π dχ / √((1 − E²)(r − r₃)(r − r₄)), r = mid − amp cos χ
    {
        let (r1, r2, r3, r4) = (10.0, 6.0, 1.9, 0.12);
        let e2 = 0.1133;
        let (mid, amp) = (0.5 * (r1 + r2), 0.5 * (r1 - r2));
        let f = |x: f64| {
            let r = mid - amp * libm::cos(x);
            1.0 / (e2 * (r - r3) * (r - r4)).sqrt()
        };
        let fd = |x: Dd| {
            let r = c(mid) - c(amp) * x.cos();
            c(1.0) / (c(e2) * (r - c(r3)) * (r - c(r4))).sqrt()
        };
        let exact = dd_gl(fd, c(0.0), Dd::PI, 12);
        let case = "half a radial period of a bound Kerr orbit";
        rules(
            &mut out,
            case,
            "; angle variable",
            &f,
            0.0,
            std::f64::consts::PI,
            exact,
        );
        for n in [4usize, 6, 8, 10, 12, 14, 16, 20, 24] {
            // periodic and even: midpoints of [0, π]
            let h = std::f64::consts::PI / n as f64;
            let v: f64 = (0..n).map(|i| f(h * (i as f64 + 0.5))).sum::<f64>() * h;
            out.push(Row {
                case: case.into(),
                method: "Trapezium rule; angle variable".into(),
                set: format!("{n} nodes"),
                evals: n as f64,
                err: ((c(v) - exact) / exact).val().abs(),
            });
        }
    }
    let mut s = String::from("case,method,setting,evals,error\n");
    for r in &out {
        writeln!(
            s,
            "{},{},{},{},{:.3e}",
            r.case, r.method, r.set, r.evals, r.err
        )
        .unwrap();
    }
    std::fs::write("results/quadrature.csv", s).unwrap();
    kerr_phi();
}

/// The radial azimuth of Kerr rays that miss the hole: the kit's quadrature against Carlson's R_F and two R_J.
fn kerr_phi() {
    use grkit_render::kerr::ell::{rf, rj};
    let mut rng = Rng::new(7);
    let mut s = String::from("a,gap,evals_kit,err_direct_gk,err_closed,evals_sinh,err_sinh\n");
    let c = Dd::cst;
    let (mut n, mut tries) = (0, 0);
    let mut sum = (0u64, 0.0f64, 0.0f64, 0.0f64, 0u64);
    // other rules in the kit's own variable: (name, evaluations, worst error, worst error where r₄ − r₃ < 0.01)
    let mut alt: Vec<(String, u64, u64, f64, f64)> = vec![];
    let gls: Vec<(usize, Gl)> = [24, 32, 48, 64]
        .into_iter()
        .map(|n| (n, Gl::new(n)))
        .collect();
    let g21 = gk21();
    while n < 4000 && tries < 4_000_000 {
        tries += 1;
        let a = [0.5, 0.9, 0.998][tries % 3];
        // photon with impact parameters near and beyond the shadow
        let lam = -9.0 + 16.0 * rng.u();
        let eta = 60.0 * rng.u();
        use grkit_render::kerr::roots::{roots, Roots};
        let (ca, cb, cc) = (
            a * a - eta - lam * lam,
            2.0 * (eta + (lam - a) * (lam - a)),
            -a * a * eta,
        );
        let Roots::Four([r1, r2, r3, r4]) = roots(ca, cb, cc) else {
            continue;
        };
        let hp = 1.0 + (1.0f64 - a * a).sqrt();
        let hm = 1.0 - (1.0f64 - a * a).sqrt();
        if !(r4 > hp * 1.0001) || r4 - r3 < 1e-9 {
            continue;
        }
        // keep a third of the sample close to critical
        if n % 3 == 0 && r4 - r3 > 0.3 {
            continue;
        }
        n += 1;
        // ∫_{r4}^∞ f/√R dr, f = a(2r − aλ)/((r − r₊)(r − r₋)), R = Π(r − r_i); roots taken as exact
        let ff = |r: f64| a * (2.0 * r - a * lam) / ((r - hp) * (r - hm));
        // the kit's change of variable
        let cc = r4.max(1.0);
        let k = |t: f64| {
            if t >= 1.0 {
                return 0.0;
            }
            let w = t / (1.0 - t);
            let r = r4 + cc * w * w;
            2.0 * cc.sqrt() * ff(r)
                / ((1.0 - t) * (1.0 - t))
                / ((r - r1) * (r - r2) * (r - r3)).sqrt()
        };
        let mut ev = 0u64;
        let (v, _, _) = grkit_render::kerr::quad::integrate(
            |t| {
                ev += 1;
                k(t)
            },
            0.0,
            1.0,
            1e-13,
        );
        // r − r₄ = (r₄ − r₃) sinh² x: dr/√((r−r₄)(r−r₃)) = 2 dx; then x = asinh(...) of a rational end map is avoided by
        // integrating to where the tail is below rounding: f/√(..) ~ 2a/r² · dr
        let gap = r4 - r3;
        let xm = 0.5 * (4e17 / gap).ln();
        let g = |x: f64| {
            let sh = libm::sinh(x);
            let r = r4 + gap * sh * sh;
            2.0 * ff(r) / ((r - r1) * (r - r2)).sqrt()
        };
        let mut ev2 = 0u64;
        let v2 = grkit_render::kerr::quad::integrate(
            |x| {
                ev2 += 1;
                g(x)
            },
            0.0,
            xm,
            1e-13,
        )
        .0;
        // truth in double-double, same variable
        let gd = |x: Dd| {
            let sh = dsinh(x).0;
            let r = c(r4) + (c(r4) - c(r3)) * sh * sh;
            c(2.0) * c(a) * (c(2.0) * r - c(a) * c(lam))
                / ((r - c(hp)) * (r - c(hm)) * ((r - c(r1)) * (r - c(r2))).sqrt())
        };
        if n > 600 && n % 40 != 0 {
            sum.0 += ev;
            sum.4 += ev2;
            continue;
        }
        let exact = dd_gl(gd, c(0.0), c(xm + 6.0), 30);
        {
            let ex = exact.val();
            let mut rs: Vec<(String, f64, u64)> = vec![];
            for tol in [1e-13, 1e-10, 1e-7] {
                let mut e = 0;
                let v = grkit_render::kerr::quad::integrate(
                    |t| {
                        e += 1;
                        k(t)
                    },
                    0.0,
                    1.0,
                    tol,
                )
                .0;
                rs.push((format!("the kit's GK15 at {tol:e}"), v, e));
            }
            for tol in [1e-13, 1e-10, 1e-7] {
                let (v, e) = g21.adaptive(k, 0.0, 1.0, tol / ex.abs().max(1e-3), true);
                rs.push((format!("GK21 with QUADPACK's estimate at {tol:e}"), v, e));
            }
            for (n, gl) in &gls {
                let (v, e) = gl.run(k, 0.0, 1.0);
                rs.push((format!("Gauss-Legendre with {n} nodes"), v, e));
            }
            // split off the sharp part: x = asinh √((r − r₄)/gap) out to r = 3 r₄, then 1/r
            for (n, gl) in &gls {
                let rs_ = 3.0 * r4;
                let x1 = libm::asinh(((rs_ - r4) / gap).sqrt());
                let (v1, e1) = gl.run(g, 0.0, x1);
                let (v2, e2) = Gl(gls[0].1 .0.clone()).run(
                    |u| {
                        let r = 1.0 / u;
                        ff(r) / (u * u * ((r - r1) * (r - r2) * (r - r3) * (r - r4)).sqrt())
                    },
                    0.0,
                    1.0 / rs_,
                );
                rs.push((
                    format!("Gauss-Legendre with {n} + 24 nodes; sinh variable then 1/r"),
                    v1 + v2,
                    e1 + e2,
                ));
            }
            if alt.is_empty() {
                alt = rs.iter().map(|r| (r.0.clone(), 0, 0, 0.0, 0.0)).collect();
            }
            for (a, r) in alt.iter_mut().zip(&rs) {
                let er = (c(r.1) - exact).val().abs();
                a.1 += r.2;
                a.2 += 1;
                a.3 = a.3.max(er);
                if gap < 0.01 {
                    a.4 = a.4.max(er);
                }
            }
        }
        // closed form
        let m = (r3 - r2) * (r4 - r1) / ((r3 - r1) * (r4 - r2));
        let kk = (r4 - r1) / (r3 - r1);
        let x2 = 1.0 / kk;
        let x = x2.sqrt();
        let (c2, d2) = (gap / (r4 - r1), gap / (r4 - r2)); // 1 − x², 1 − m x² exactly
        let _ = m;
        let f1 = x * rf(c2, d2, 1.0);
        let pref = 2.0 / ((r3 - r1) * (r4 - r2)).sqrt();
        // 1 − n x² with n = k (r₃ − p)/(r₄ − p): = (r₄ − r₃)/(r₄ − p)
        let part = |p: f64| {
            pref / (r4 - p)
                * (f1 - kk * gap / (r4 - p) * x * x2 / 3.0 * rj(c2, d2, 1.0, gap / (r4 - p)))
        };
        let (cp, cm) = (
            a * (2.0 * hp - a * lam) / (hp - hm),
            -a * (2.0 * hm - a * lam) / (hp - hm),
        );
        let v3 = cp * part(hp) + cm * part(hm);
        let e = |v: f64| (c(v) - exact).val().abs();
        writeln!(
            s,
            "{a},{gap:.3e},{ev},{:.2e},{:.2e},{ev2},{:.2e}",
            e(v),
            e(v3),
            e(v2)
        )
        .unwrap();
        sum.0 += ev;
        sum.1 = sum.1.max(e(v));
        sum.2 = sum.2.max(e(v3));
        sum.3 = sum.3.max(e(v2));
        sum.4 += ev2;
    }
    eprintln!("Kerr radial azimuth over {n} rays: kit-style quadrature {:.1} evals, worst {:.1e} rad; sinh variable {:.1} evals, worst {:.1e}; closed form (one R_F and two R_J) worst {:.1e}", sum.0 as f64 / n as f64, sum.1, sum.4 as f64 / n as f64, sum.3, sum.2);
    std::fs::write("results/kerr_phi.csv", s).unwrap();
    let mut t = String::from("method,mean evals,worst error,worst error near critical\n");
    for a in &alt {
        writeln!(
            t,
            "{},{:.1},{:.1e},{:.1e}",
            a.0,
            a.1 as f64 / a.2 as f64,
            a.3,
            a.4
        )
        .unwrap();
    }
    eprint!("{t}");
    std::fs::write("results/kerr_phi_rules.csv", t).unwrap();
    // what the kit's own tracer spends, over a real camera's pixels
    use grkit_render::kerr::ray::*;
    for a in [0.5, 0.9, 0.998] {
        let h = Hole::new(a);
        let st = Station::new(&h, 30.0, 1.3);
        let (mut tot, mut cnt, mut mx) = (0u64, 0u64, 0u32);
        for i in 0..160 {
            for j in 0..90 {
                let (x, y) = ((i as f64 - 79.5) / 160.0 * 1.0, (j as f64 - 44.5) / 160.0);
                let nrm = (1.0 + x * x + y * y).sqrt();
                let (_, t) = trace(&h, &st, [-1.0 / nrm, y / nrm, x / nrm]);
                if t.evals > 0 {
                    tot += t.evals as u64;
                    cnt += 1;
                    mx = mx.max(t.evals);
                }
            }
        }
        eprintln!(
            "the kit's tracer, a = {a}: {:.1} evaluations a ray over {cnt} rays, most {mx}",
            tot as f64 / cnt as f64
        );
    }
}
