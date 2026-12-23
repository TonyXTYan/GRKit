//! Massive bodies (srkit-gravity's job): an eccentric two-body orbit, a planetary system, the Pythagorean three-body
//! problem, and 1PN dynamics. For each run: evaluations, error against an independent reference, drift of the
//! invariants, and (by repeating the same steps in double-double) how much of the error is truncation.
use numerics_bench::ode::*;
use numerics_bench::real::*;
use numerics_bench::tableaux::*;
use std::fmt::Write as _;

// ---------------------------------------------------------------- two bodies, mu = a = 1

fn kep<T: Real>(y: &[T; 4]) -> [T; 4] {
    let r2 = y[0] * y[0] + y[1] * y[1];
    let i = T::cst(1.0) / (r2 * r2.sqrt());
    [y[2], y[3], -(y[0] * i), -(y[1] * i)]
}
fn peri<T: Lift>(e: f64) -> [T; 4] {
    // rp = 1 − e exactly; the speed is rounded in T, so the orbit's own elements are read back from the start
    [
        T::cst(1.0 - e),
        T::cst(0.0),
        T::cst(0.0),
        (T::cst(1.0 + e) / T::cst(1.0 - e)).sqrt(),
    ]
}
/// The exact state a time `t` after the state `y0`, at 200 bits (elliptic, by eccentric anomaly).
fn kepler_exact(y0: &[f64; 4], t: f64) -> [rug::Float; 4] {
    let p = 200;
    let m = |x: f64| rug::Float::with_val(p, x);
    let mul = |a: &rug::Float, b: &rug::Float| rug::Float::with_val(p, a * b);
    let (x, y, vx, vy) = (m(y0[0]), m(y0[1]), m(y0[2]), m(y0[3]));
    let r = (mul(&x, &x) + mul(&y, &y)).sqrt();
    let v2 = mul(&vx, &vx) + mul(&vy, &vy);
    let alpha: rug::Float = m(2.0) / &r - &v2;
    let a: rug::Float = 1 / alpha;
    let sq = a.clone().sqrt();
    let sig = mul(&x, &vx) + mul(&y, &vy);
    let ec: rug::Float = 1 - mul(&r, &rug::Float::with_val(p, 1 / &a));
    let es: rug::Float = rug::Float::with_val(p, &sig / &sq);
    let n: rug::Float = 1 / mul(&a, &sq);
    // Kepler's equation for the change x = E − E0:  x − ec sin x + es (1 − cos x) = n t
    let two_pi = m(2.0) * rug::Float::with_val(p, rug::float::Constant::Pi);
    let nt = mul(&n, &m(t));
    let turns = rug::Float::with_val(p, &nt / &two_pi).floor();
    let target = nt - mul(&turns, &two_pi);
    let f = |x: &rug::Float| {
        let (s, c) = x.clone().sin_cos(m(0.0));
        let v: rug::Float = x.clone() - mul(&ec, &s) + mul(&es, &(1 - c.clone())) - &target;
        let d: rug::Float = 1 - mul(&ec, &c) + mul(&es, &s);
        (v, d)
    };
    let (mut lo, mut hi) = (m(-1.0), m(8.0));
    let mut z = target.clone();
    for _ in 0..400 {
        let (v, d) = f(&z);
        if v.is_zero() {
            break;
        }
        if v > 0 {
            hi = z.clone()
        } else {
            lo = z.clone()
        }
        let mut nz: rug::Float = z.clone() - rug::Float::with_val(p, &v / &d);
        if nz <= lo || nz >= hi {
            nz = rug::Float::with_val(p, &lo + &hi) / 2;
        }
        let ch = rug::Float::with_val(p, &nz - &z).abs();
        z = nz;
        if ch < 1e-58 {
            break;
        }
    }
    let (s, c) = z.clone().sin_cos(m(0.0));
    let omc: rug::Float = 1 - c.clone();
    let ar = rug::Float::with_val(p, &a / &r);
    let ff: rug::Float = 1 - mul(&ar, &omc);
    let g: rug::Float = target / &n + rug::Float::with_val(p, s.clone() - &z) / &n;
    let xn = mul(&ff, &x) + mul(&g, &vx);
    let yn = mul(&ff, &y) + mul(&g, &vy);
    let rn = (mul(&xn, &xn) + mul(&yn, &yn)).sqrt();
    let fd: rug::Float = -mul(&sq, &s) / mul(&r, &rn);
    let gd: rug::Float = 1 - mul(&a, &omc) / &rn;
    let vxn = mul(&fd, &x) + mul(&gd, &vx);
    let vyn = mul(&fd, &y) + mul(&gd, &vy);
    [xn, yn, vxn, vyn]
}
/// Errors of a state against the truth: relative position error, and those of E, L and the orbit's phase.
fn judge(y: &[f64; 4], tr: &[rug::Float; 4], y0: &[f64; 4]) -> (f64, f64, f64) {
    let p = 200;
    let d = |i: usize| rug::Float::with_val(p, &tr[i] - y[i]).to_f64();
    let r = tr[0].to_f64().hypot(tr[1].to_f64());
    let el = |y: &[f64; 4]| {
        let m = |x: f64| Dd::cst(x);
        let r = (m(y[0]) * m(y[0]) + m(y[1]) * m(y[1])).sqrt();
        let en = (m(y[2]) * m(y[2]) + m(y[3]) * m(y[3])) * m(0.5) - m(1.0) / r;
        (en, m(y[0]) * m(y[3]) - m(y[1]) * m(y[2]))
    };
    let (e0, l0) = el(y0);
    let (e1, l1) = el(y);
    (
        d(0).hypot(d(1)) / r,
        ((e1 - e0) / e0).val().abs(),
        ((l1 - l0) / l0).val().abs(),
    )
}

/// The steps are f64 and their sum misses `t_end` by a rounding; a reference is carried over that last gap.
fn land<const N: usize>(r: Run<Dd, N>, t_end: f64, f: impl Fn(&[Dd; N]) -> [Dd; N]) -> [Dd; N] {
    let mut gap = Dd::cst(t_end);
    for h in &r.hs {
        gap = gap - Dd::cst(*h);
    }
    let k = f(&r.y);
    core::array::from_fn(|i| r.y[i] + gap * k[i])
}

struct Row {
    case: String,
    method: String,
    set: String,
    evals: f64,
    steps: u64,
    err: f64,
    trunc: f64,
    de: f64,
    dl: f64,
}
fn rows_to_csv(v: &[Row]) -> String {
    let mut s = String::from("case,method,setting,evals,steps,error,truncation,dE/E,dL/L\n");
    for r in v {
        writeln!(
            s,
            "{},{},{},{:.0},{},{:.3e},{:.3e},{:.3e},{:.3e}",
            r.case,
            r.method.replace(',', "-"),
            r.set,
            r.evals,
            r.steps,
            r.err,
            r.trunc,
            r.de,
            r.dl
        )
        .unwrap();
    }
    s
}

/// Mikkola and Tanikawa's logarithmic Hamiltonian: `dt = h/(T + B)` for a drift, `h/U` for a kick, `B = U − T` fixed.
/// Leapfrog in it follows a two-body orbit exactly, with an error in time only. State `[x, v, t]`.
fn logh_sub<T: Real, const M: usize, const N: usize>(
    u_acc: &mut impl FnMut(&[T; N]) -> (T, [T; N]),
    masses: &[f64],
    y: &[T; N],
    b: T,
    h: T,
    n: usize,
) -> [T; N] {
    // N = 2·M + 1; masses[i] weights coordinate i in T = Σ m v²/2
    let mut y = *y;
    let half = T::cst(0.5);
    let drift = |y: &mut [T; N], h: T| {
        let mut ke = T::cst(0.0);
        for i in 0..M {
            ke = ke + T::cst(masses[i]) * y[M + i] * y[M + i];
        }
        let dt = h / (half * ke + b);
        for i in 0..M {
            let v = y[M + i];
            y[i] = y[i] + dt * v;
        }
        y[2 * M] = y[2 * M] + dt;
    };
    drift(&mut y, half * h);
    for j in 0..n {
        let (u, a) = u_acc(&y);
        let dt = h / u;
        for i in 0..M {
            y[M + i] = y[M + i] + dt * a[M + i];
        }
        drift(&mut y, if j + 1 == n { half * h } else { h });
    }
    y
}
struct LogH<'a, T, F> {
    f: F,
    m: &'a [f64],
    b: T,
}
impl<'a, T: Real, const N: usize, F: FnMut(&[T; N]) -> (T, [T; N])> Base<T, N> for LogH<'a, T, F> {
    fn begin(&mut self, _: &[T; N]) -> u64 {
        0
    }
    fn advance(&mut self, y: &[T; N], h: f64, n: usize) -> ([T; N], u64) {
        let hh = T::cst(h) / T::cst(n as f64);
        let r = match N {
            5 => logh_sub::<T, 2, N>(&mut self.f, self.m, y, self.b, hh, n),
            13 => logh_sub::<T, 6, N>(&mut self.f, self.m, y, self.b, hh, n),
            _ => unreachable!(),
        };
        (r, n as u64)
    }
}

/// Fixed steps in the fictitious time, then a secant search on the last step's length to land on `t_end`.
fn logh_fixed(
    mut f: impl FnMut(&[f64; 5]) -> (f64, [f64; 5]),
    m: &[f64],
    b: f64,
    y0: [f64; 5],
    h: f64,
    w: &[f64],
    t_end: f64,
) -> ([f64; 5], u64, u64) {
    let (mut y, mut ev, mut st) = (y0, 0, 0);
    let mut step = |y: &[f64; 5], h: f64, ev: &mut u64| {
        let mut z = *y;
        for c in w {
            z = logh_sub::<f64, 2, 5>(&mut f, m, &z, b, c * h, 1);
            *ev += 1;
        }
        z
    };
    loop {
        let z = step(&y, h, &mut ev);
        if z[4] >= t_end {
            let (mut s0, mut t0, mut s1, mut t1) = (0.0, y[4], h, z[4]);
            let mut z = z;
            for _ in 0..12 {
                if (t1 - t_end).abs() <= 1e-15 * t_end || t1 == t0 {
                    break;
                }
                let s2 = s1 + (t_end - t1) * (s1 - s0) / (t1 - t0);
                s0 = s1;
                t0 = t1;
                s1 = s2;
                z = step(&y, s1, &mut ev);
                t1 = z[4];
            }
            return (z, ev, st + 1);
        }
        y = z;
        st += 1;
    }
}

/// Taylor coefficients of the two-body problem to order `p`, by the usual recurrences.
fn kep_jet<T: Real>(y: &[T; 4], p: usize) -> Vec<[T; 4]> {
    let z = T::cst(0.0);
    let mut c = vec![[z; 4]; p + 1];
    c[0] = *y;
    let (mut r2, mut q) = (vec![z; p + 1], vec![z; p + 1]); // q = r^-3
    for k in 0..p {
        let mut s = z;
        for j in 0..=k {
            s = s + c[j][0] * c[k - j][0] + c[j][1] * c[k - j][1];
        }
        r2[k] = s;
        if k == 0 {
            q[0] = T::cst(1.0) / (s * s.sqrt());
        } else {
            let mut a = z;
            for j in 0..k {
                a = a + T::cst(-1.5 * (k - j) as f64 - j as f64) * r2[k - j] * q[j];
            }
            q[k] = a / (T::cst(k as f64) * r2[0]);
        }
        let (mut ax, mut ay) = (z, z);
        for j in 0..=k {
            ax = ax - q[j] * c[k - j][0];
            ay = ay - q[j] * c[k - j][1];
        }
        let i = T::cst(1.0) / T::cst(k as f64 + 1.0);
        c[k + 1] = [c[k][2] * i, c[k][3] * i, ax * i, ay * i];
    }
    c
}
/// Jorba and Zou 2005: order from the tolerance, step from the last two coefficients.
fn taylor_run<T: Real, const N: usize>(
    jet: impl Fn(&[T; N], usize) -> Vec<[T; N]>,
    y0: [T; N],
    t_end: f64,
    tol: f64,
) -> ([T; N], u64, usize) {
    let p = (-0.5 * tol.ln() + 1.0).ceil() as usize;
    let (mut y, mut t, mut n) = (y0, 0.0, 0);
    let mut carry = [T::cst(0.0); N];
    while t < t_end {
        let c = jet(&y, p);
        let nrm = |k: usize| c[k].iter().map(|v| v.val().abs()).fold(0.0, f64::max);
        let y0n = nrm(0).max(1e-300);
        let rho = (y0n / nrm(p - 1))
            .powf(1.0 / (p as f64 - 1.0))
            .min((y0n / nrm(p)).powf(1.0 / p as f64));
        let h = (rho * (-2.0 - 0.7 / (p as f64 - 1.0)).exp()).min(t_end - t);
        let hh = T::cst(h);
        for i in 0..N {
            let mut a = c[p][i];
            for k in (1..p).rev() {
                a = a * hh + c[k][i];
            }
            let x = a * hh + carry[i];
            let s = y[i] + x;
            carry[i] = x - (s - y[i]);
            y[i] = s;
        }
        t += h;
        n += 1;
    }
    (y, n, p)
}

fn two_body() -> Vec<Row> {
    let hs: Vec<_> = [(0.2, 1000.0), (0.9, 100.0), (0.999, 10.0)]
        .into_iter()
        .map(|c| std::thread::spawn(move || two_body_case(c)))
        .collect();
    hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
}
fn two_body_case(c: (f64, f64)) -> Vec<Row> {
    let mut out = vec![];
    let per = 2.0 * std::f64::consts::PI;
    {
        let (e, orbits) = c;
        let case = format!("two bodies e={e}; {orbits} orbits");
        let t_end = per * (orbits + 0.3);
        let y0 = peri::<f64>(e);
        let y0d: [Dd; 4] = y0.map(Dd::cst);
        let truth = kepler_exact(&y0, t_end);
        let mut push = |m: &str, set: String, r: Run<f64, 4>, tr: Option<[Dd; 4]>| {
            let (err, de, dl) = judge(&r.y, &truth, &y0);
            let trunc = tr
                .map(|d| judge(&d.map(|v| v.hi), &truth, &y0).0)
                .unwrap_or(f64::NAN);
            out.push(Row {
                case: case.clone(),
                method: m.into(),
                set,
                evals: r.evals as f64,
                steps: r.steps,
                err,
                trunc,
                de,
                dl,
            });
        };
        // fixed steps
        let mut list: Vec<(String, Vec<f64>, Vec<f64>)> = compositions()
            .into_iter()
            .map(|c| {
                let (a, b) = as_split(&c.w);
                (c.name.to_string(), a, b)
            })
            .collect();
        list.extend(splits().into_iter().map(|s| (s.name.to_string(), s.a, s.b)));
        let acc = |y: &[f64; 4]| kep(y);
        let accd = |y: &[Dd; 4]| kep(y);
        for (name, a, b) in &list {
            let stages = b.iter().filter(|x| **x != 0.0).count() as f64;
            for per_orbit in [100.0, 300.0, 1000.0, 3000.0, 10000.0] {
                if e == 0.2 && per_orbit > 3000.0 {
                    continue;
                }
                let n = (per_orbit / stages * (orbits + 0.3)).ceil() as usize;
                let h = t_end / n as f64;
                let r = split_run(a, b, acc, y0, h, n, false, |_| {});
                let d = split_run(a, b, accd, y0d, h, n, false, |_| {});
                push(name, format!("{per_orbit} evals/orbit"), r, Some(d.y));
                if per_orbit == 3000.0
                    && (name.starts_with("Blanes-Moan 6") || name.starts_with("Yoshida 4"))
                {
                    let r = split_run(a, b, acc, y0, h, n, true, |_| {});
                    push(
                        &format!("{name}; compensated"),
                        format!("{per_orbit} evals/orbit"),
                        r,
                        Some(d.y),
                    );
                }
            }
        }
        // adaptive
        for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
            for tb in [&DP54, &TSIT5, &DOP853, &VERN9] {
                let r = adaptive(tb, kep, y0, t_end, Opts::tol(tol), |_| false, |_, _| {});
                let d = replay(tb, kep, y0d, &r.hs);
                push(tb.name, format!("rtol {tol:e}"), r, Some(d));
                if tol <= 1e-12 {
                    let mut o = Opts::tol(tol);
                    o.compensated = true;
                    let r = adaptive(tb, kep, y0, t_end, o, |_| false, |_, _| {});
                    let d = replay(tb, kep, y0d, &r.hs);
                    push(
                        &format!("{}; compensated", tb.name),
                        format!("rtol {tol:e}"),
                        r,
                        Some(d),
                    );
                }
            }
            for comp in [false, true] {
                if comp && tol > 1e-12 {
                    continue;
                }
                let mut o = Opts::tol(tol);
                o.compensated = comp;
                let mut b = Midpoint::new(kep::<f64>);
                let r = gbs(&mut b, y0, t_end, o, 12, |_, s| s, |_| false, |_, _| {});
                push(
                    if comp {
                        "Bulirsch-Stoer; compensated"
                    } else {
                        "Bulirsch-Stoer"
                    },
                    format!("rtol {tol:e}"),
                    r,
                    None,
                );
                // logarithmic Hamiltonian under extrapolation, landing on t
                let y5 = [y0[0], y0[1], y0[2], y0[3], 0.0];
                let f = |y: &[f64; 5]| {
                    let r2 = y[0] * y[0] + y[1] * y[1];
                    let u = 1.0 / r2.sqrt();
                    let i = u / r2;
                    (u, [0.0, 0.0, -y[0] * i, -y[1] * i, 0.0])
                };
                let bind = 1.0 / y0[0] - 0.5 * y0[3] * y0[3];
                let m = [1.0; 2];
                let mut b = LogH { f, m: &m, b: bind };
                let r = gbs(&mut b, y5, t_end, o, 12, |y, _| y[4], |_| false, |_, _| {});
                push(
                    if comp {
                        "Log-Hamiltonian leapfrog + extrapolation; compensated"
                    } else {
                        "Log-Hamiltonian leapfrog + extrapolation"
                    },
                    format!("rtol {tol:e}"),
                    Run {
                        y: [r.y[0], r.y[1], r.y[2], r.y[3]],
                        t: r.t,
                        evals: r.evals,
                        steps: r.steps,
                        ok: r.ok,
                        hs: vec![],
                    },
                    None,
                );
            }
            // Taylor: work in evaluation-equivalents, by counted operations
            let (y, n, p) = taylor_run(|y, p| kep_jet(y, p), y0, t_end, tol);
            ops();
            let c = y0.map(Cnt);
            let _ = kep(&c);
            let one = ops();
            let _ = kep_jet(&c, p);
            let jet = ops();
            let (d, _, _) = taylor_run(|y, p| kep_jet(y, p), y0d, t_end, tol);
            push(
                "Taylor series; compensated",
                format!("rtol {tol:e} order {p}"),
                Run {
                    y,
                    t: t_end,
                    evals: (n as f64 * jet as f64 / one as f64) as u64,
                    steps: n,
                    ok: true,
                    hs: vec![],
                },
                Some(d),
            );
        }
        for s in [4usize, 6, 8] {
            let g = Gauss::<f64>::new(s);
            let gd = Gauss::<Dd>::new(s);
            for per_orbit in [6.0, 12.0, 25.0, 50.0, 100.0, 200.0] {
                if e > 0.5 && per_orbit < 25.0 {
                    continue;
                }
                let n = (per_orbit * (orbits + 0.3)).ceil() as usize;
                let h = t_end / n as f64;
                let r = g.run(kep, y0, h, n, 1e-16);
                let d = gd.run(kep, y0d, h, n, 1e-20);
                push(
                    &format!("Gauss-Legendre {} (implicit); compensated", 2 * s),
                    format!("{per_orbit} steps/orbit"),
                    r,
                    Some(d.y),
                );
            }
        }
        // the logarithmic Hamiltonian with fixed steps: as cheap and as fixed as the kit's leapfrog
        for (cn, w) in [
            ("leapfrog", vec![1.0]),
            ("Yoshida 4", compositions()[1].w.clone()),
            ("Suzuki 4", compositions()[2].w.clone()),
            ("Kahan-Li 8", compositions()[5].w.clone()),
        ] {
            for per_orbit in [30.0, 100.0, 300.0, 1000.0, 3000.0] {
                let nst = w.len() as f64;
                // one orbit is 2π/n of T + B integrated: ∮ (T + B) dt = 2π for mu = a = 1
                let f = |y: &[f64; 5]| {
                    let r2 = y[0] * y[0] + y[1] * y[1];
                    let u = 1.0 / r2.sqrt();
                    let i = u / r2;
                    (u, [0.0, 0.0, -y[0] * i, -y[1] * i, 0.0])
                };
                let bind = 1.0 / y0[0] - 0.5 * y0[3] * y0[3];
                let (yy, ev, st) = logh_fixed(
                    f,
                    &[1.0; 2],
                    bind,
                    [y0[0], y0[1], y0[2], y0[3], 0.0],
                    per * nst / per_orbit,
                    &w,
                    t_end,
                );
                push(
                    &format!("Log-Hamiltonian {cn}; fixed step"),
                    format!("{per_orbit} evals/orbit"),
                    Run {
                        y: [yy[0], yy[1], yy[2], yy[3]],
                        t: t_end,
                        evals: ev,
                        steps: st,
                        ok: true,
                        hs: vec![],
                    },
                    None,
                );
            }
        }
        // the kit's own closed form
        let x = srkit_core::Vec3::new(y0[0], 0.0, 0.0);
        let v = srkit_core::Vec3::new(0.0, y0[3], 0.0);
        let s = srkit_gravity::kepler::propagate(1.0, x, v, t_end);
        push(
            "Closed form (srkit-gravity kepler::propagate)",
            "one step".into(),
            Run {
                y: [s.x.x, s.x.y, s.v.x, s.v.y],
                t: t_end,
                evals: 11.0 as u64,
                steps: 1,
                ok: true,
                hs: vec![],
            },
            None,
        );
    }
    out
}

// ---------------------------------------------------------------- the Pythagorean problem

const PM: [f64; 3] = [3.0, 4.0, 5.0];
fn pyth<T: Real>(y: &[T; 12]) -> (T, [T; 12]) {
    let mut a = [T::cst(0.0); 12];
    let mut u = T::cst(0.0);
    for i in 0..3 {
        for j in i + 1..3 {
            let (dx, dy) = (y[2 * j] - y[2 * i], y[2 * j + 1] - y[2 * i + 1]);
            let r2 = dx * dx + dy * dy;
            let r = r2.sqrt();
            let q = T::cst(1.0) / (r2 * r);
            u = u + T::cst(PM[i] * PM[j]) / r;
            let (fi, fj) = (T::cst(PM[j]) * q, T::cst(PM[i]) * q);
            a[6 + 2 * i] = a[6 + 2 * i] + dx * fi;
            a[7 + 2 * i] = a[7 + 2 * i] + dy * fi;
            a[6 + 2 * j] = a[6 + 2 * j] - dx * fj;
            a[7 + 2 * j] = a[7 + 2 * j] - dy * fj;
        }
    }
    for i in 0..6 {
        a[i] = y[6 + i];
    }
    (u, a)
}
fn pyth0<T: Real>() -> [T; 12] {
    [
        1.0, 3.0, -2.0, -1.0, 1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    ]
    .map(T::cst)
}
fn pyth_energy(y: &[f64; 12]) -> f64 {
    let d = y.map(Dd::cst);
    let u = pyth(&d).0;
    let mut k = Dd::cst(0.0);
    for i in 0..3 {
        k = k + Dd::cst(0.5 * PM[i]) * (d[6 + 2 * i] * d[6 + 2 * i] + d[7 + 2 * i] * d[7 + 2 * i]);
    }
    (k - u).val()
}
fn pythagorean() -> Vec<Row> {
    let mut out = vec![];
    let ends = [15.0, 20.0, 60.0];
    let e0 = pyth_energy(&pyth0::<f64>());
    // reference in double-double at 1e-24, and again at 1e-22 to show that it has converged
    let run = |t: f64, tol: f64| {
        let mut b = Midpoint::new(|y: &[Dd; 12]| pyth(y).1);
        let mut o = Opts::tol(tol);
        o.atol = tol * 1e-2;
        land(
            gbs(
                &mut b,
                pyth0::<Dd>(),
                t,
                o,
                18,
                |_, s| s,
                |_| false,
                |_, _| {},
            ),
            t,
            |y| pyth(y).1,
        )
    };
    let hs: Vec<_> = ends
        .iter()
        .map(|&t| std::thread::spawn(move || (run(t, 1e-24), run(t, 1e-22))))
        .collect();
    let refs: Vec<([Dd; 12], [Dd; 12])> = hs.into_iter().map(|h| h.join().unwrap()).collect();
    for (t_end, (rf, rf2)) in ends.iter().zip(&refs) {
        let case = format!("Pythagorean three bodies to t={t_end}");
        let dist = |y: &[f64; 12]| {
            (0..6)
                .map(|i| (rf[i] - Dd::cst(y[i])).val().powi(2))
                .sum::<f64>()
                .sqrt()
        };
        let agree = (0..6)
            .map(|i| (rf[i] - rf2[i]).val().powi(2))
            .sum::<f64>()
            .sqrt();
        println!("{case}: two references agree to {agree:.1e}");
        let mut push = |m: &str, set: String, r: Run<f64, 12>| {
            let ok = r.ok && r.y.iter().all(|v| v.is_finite());
            out.push(Row {
                case: case.clone(),
                method: m.into(),
                set,
                evals: r.evals as f64,
                steps: r.steps,
                err: if ok { dist(&r.y) } else { f64::INFINITY },
                trunc: f64::NAN,
                de: ((pyth_energy(&r.y) - e0) / e0).abs(),
                dl: f64::NAN,
            });
        };
        let mut list: Vec<(String, Vec<f64>, Vec<f64>)> = compositions()
            .into_iter()
            .map(|c| {
                let (a, b) = as_split(&c.w);
                (c.name.to_string(), a, b)
            })
            .collect();
        list.extend(splits().into_iter().map(|s| (s.name.to_string(), s.a, s.b)));
        for (name, a, b) in &list {
            if !(name.starts_with("Leap")
                || name.contains('4')
                || name.starts_with("Kahan-Li 8")
                || name.starts_with("Blanes-Moan 6"))
            {
                continue;
            }
            let st = b.iter().filter(|x| **x != 0.0).count() as f64;
            for total in [3e4, 3e5, 3e6] {
                let n = (total / st) as usize;
                push(
                    name,
                    format!("fixed step {:.1e}", t_end / n as f64),
                    split_run(
                        a,
                        b,
                        |y: &[f64; 12]| pyth(y).1,
                        pyth0(),
                        t_end / n as f64,
                        n,
                        false,
                        |_| {},
                    ),
                );
            }
        }
        for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
            for tb in [&DP54, &DOP853, &VERN9] {
                push(
                    tb.name,
                    format!("rtol {tol:e}"),
                    adaptive(
                        tb,
                        |y: &[f64; 12]| pyth(y).1,
                        pyth0(),
                        *t_end,
                        Opts::tol(tol),
                        |_| false,
                        |_, _| {},
                    ),
                );
            }
            let mut b = Midpoint::new(|y: &[f64; 12]| pyth(y).1);
            push(
                "Bulirsch-Stoer",
                format!("rtol {tol:e}"),
                gbs(
                    &mut b,
                    pyth0(),
                    *t_end,
                    Opts::tol(tol),
                    12,
                    |_, s| s,
                    |_| false,
                    |_, _| {},
                ),
            );
            let mut m = [0.0; 6];
            for i in 0..3 {
                m[2 * i] = PM[i];
                m[2 * i + 1] = PM[i];
            }
            let f = |y: &[f64; 13]| {
                let mut z = [0.0; 12];
                z.copy_from_slice(&y[..12]);
                let (u, a) = pyth(&z);
                let mut o = [0.0; 13];
                o[..12].copy_from_slice(&a);
                (u, o)
            };
            let mut b = LogH { f, m: &m, b: -e0 };
            let mut y = [0.0; 13];
            y[..12].copy_from_slice(&pyth0::<f64>());
            let r = gbs(
                &mut b,
                y,
                *t_end,
                Opts::tol(tol),
                12,
                |y, _| y[12],
                |_| false,
                |_, _| {},
            );
            let mut z = [0.0; 12];
            z.copy_from_slice(&r.y[..12]);
            push(
                "Log-Hamiltonian leapfrog + extrapolation",
                format!("rtol {tol:e}"),
                Run {
                    y: z,
                    t: r.t,
                    evals: r.evals,
                    steps: r.steps,
                    ok: r.ok,
                    hs: vec![],
                },
            );
        }
    }
    out
}

// ---------------------------------------------------------------- first post-Newtonian dynamics

const GM: [f64; 2] = [0.7, 0.3];
thread_local! {
    /// `c²` in units of `GM/a`, set per case so that `GM/(r c²)` is about 0.01 at periapsis: beyond that 1PN means little.
    static C2: std::cell::Cell<f64> = const { std::cell::Cell::new(100.0) };
}
fn c2() -> f64 {
    C2.with(|c| c.get())
}
/// Einstein-Infeld-Hoffmann accelerations of two bodies in a plane, `(Newtonian, 1PN)`: `[x1 y1 x2 y2]`.
fn eih<T: Real>(x: &[T; 4], v: &[T; 4]) -> ([T; 4], [T; 4]) {
    let k = |c: f64| T::cst(c);
    let (dx, dy) = (x[0] - x[2], x[1] - x[3]);
    let r2 = dx * dx + dy * dy;
    let r = r2.sqrt();
    let (nx, ny) = (dx / r, dy / r);
    let mut an = [k(0.0); 4];
    let mut ap = [k(0.0); 4];
    for a in 0..2 {
        let b = 1 - a;
        let s = if a == 0 { k(1.0) } else { k(-1.0) };
        let (nx, ny) = (s * nx, s * ny);
        let (ma, mb) = (k(GM[a]), k(GM[b]));
        let (vax, vay, vbx, vby) = (v[2 * a], v[2 * a + 1], v[2 * b], v[2 * b + 1]);
        let g = mb / r2;
        an[2 * a] = -(g * nx);
        an[2 * a + 1] = -(g * ny);
        let nvb = nx * vbx + ny * vby;
        let br = -(vax * vax + vay * vay) - k(2.0) * (vbx * vbx + vby * vby)
            + k(4.0) * (vax * vbx + vay * vby)
            + k(1.5) * nvb * nvb
            + k(5.0) * ma / r
            + k(4.0) * mb / r;
        let q = nx * (k(4.0) * vax - k(3.0) * vbx) + ny * (k(4.0) * vay - k(3.0) * vby);
        ap[2 * a] = g * (nx * br + (vax - vbx) * q) / k(c2());
        ap[2 * a + 1] = g * (ny * br + (vay - vby) * q) / k(c2());
    }
    (an, ap)
}
fn split8<T: Real>(y: &[T; 8]) -> ([T; 4], [T; 4]) {
    ([y[0], y[1], y[2], y[3]], [y[4], y[5], y[6], y[7]])
}
fn pn_rhs<T: Real>(y: &[T; 8]) -> [T; 8] {
    let (x, v) = split8(y);
    let (n, p) = eih(&x, &v);
    [
        v[0],
        v[1],
        v[2],
        v[3],
        n[0] + p[0],
        n[1] + p[1],
        n[2] + p[2],
        n[3] + p[3],
    ]
}
fn pn0(e: f64) -> [f64; 8] {
    // Newtonian periapsis, total mass 1, a = 1, centre of mass at rest
    let (r, v) = (1.0 - e, ((1.0 + e) / (1.0 - e)).sqrt());
    [
        GM[1] * r,
        0.0,
        -GM[0] * r,
        0.0,
        0.0,
        GM[1] * v,
        0.0,
        -GM[0] * v,
    ]
}
fn pn_energy(y: &[f64; 8]) -> f64 {
    use srkit_gravity::nbody::{energy_1pn, Body, Params};
    let b: Vec<Body> = (0..2)
        .map(|i| {
            Body::new(
                GM[i],
                srkit_core::Vec3::new(y[2 * i], y[2 * i + 1], 0.0),
                srkit_core::Vec3::new(y[4 + 2 * i], y[5 + 2 * i], 0.0),
            )
        })
        .collect();
    energy_1pn(&Params::newtonian(1.0, c2().sqrt()).with_1pn(), &b)
}
/// The kit's 1PN step: an implicit half-kick by fixed-point iteration, a drift, an explicit half-kick.
fn kit_pn_step(y: &mut [f64; 8], h: f64, ev: &mut u64) {
    let v0 = [y[4], y[5], y[6], y[7]];
    let mut w = v0;
    let x = [y[0], y[1], y[2], y[3]];
    for _ in 0..16 {
        let (n, p) = eih(&x, &w);
        *ev += 1;
        let (mut ch, mut sc) = (0.0f64, 0.0f64);
        for b in 0..2 {
            let nx = [
                v0[2 * b] + 0.5 * h * (n[2 * b] + p[2 * b]),
                v0[2 * b + 1] + 0.5 * h * (n[2 * b + 1] + p[2 * b + 1]),
            ];
            ch = ch.max((nx[0] - w[2 * b]).hypot(nx[1] - w[2 * b + 1]));
            sc = sc.max(nx[0].hypot(nx[1]));
            w[2 * b] = nx[0];
            w[2 * b + 1] = nx[1];
        }
        if ch <= 4.0 * f64::EPSILON * sc {
            break;
        }
    }
    for i in 0..4 {
        y[i] += h * w[i];
    }
    let (n, p) = eih(&[y[0], y[1], y[2], y[3]], &w);
    *ev += 1;
    for i in 0..4 {
        y[4 + i] = w[i] + 0.5 * h * (n[i] + p[i]);
    }
}
/// The log-Hamiltonian drift-kick-drift with Hellström and Mikkola's (2010) auxiliary velocity, explicit and symmetric
/// for forces that depend on velocity. State `[x4 v4 w4 t B]`. The 1PN force is evaluated three times a kick.
struct Gar;
impl Base<f64, 14> for Gar {
    fn begin(&mut self, _: &[f64; 14]) -> u64 {
        0
    }
    fn advance(&mut self, y: &[f64; 14], hh: f64, n: usize) -> ([f64; 14], u64) {
        let h = hh / n as f64;
        let mut y = *y;
        let mut ev = 0;
        let drift = |y: &mut [f64; 14], h: f64| {
            let ke: f64 = (0..4).map(|i| 0.5 * GM[i / 2] * y[4 + i] * y[4 + i]).sum();
            let dt = h / (ke + y[13]);
            for i in 0..4 {
                y[i] += dt * y[4 + i];
            }
            y[12] += dt;
        };
        // the kinetic term uses v on the way in and out; w only feeds the force
        drift(&mut y, 0.5 * h);
        for j in 0..n {
            let x = [y[0], y[1], y[2], y[3]];
            let r = (x[0] - x[2]).hypot(x[1] - x[3]);
            let dt = h * r / (GM[0] * GM[1]);
            let get = |y: &[f64; 14], o: usize| [y[o], y[o + 1], y[o + 2], y[o + 3]];
            let (a, p) = eih(&x, &get(&y, 8));
            for i in 0..4 {
                y[4 + i] += 0.5 * dt * (a[i] + p[i]);
            }
            let v = get(&y, 4);
            let (a, p) = eih(&x, &v);
            for i in 0..4 {
                y[8 + i] += dt * (a[i] + p[i]);
                y[13] -= dt * GM[i / 2] * v[i] * p[i];
            }
            let (a, p) = eih(&x, &get(&y, 8));
            for i in 0..4 {
                y[4 + i] += 0.5 * dt * (a[i] + p[i]);
            }
            ev += 3;
            drift(&mut y, if j + 1 == n { 0.5 * h } else { h });
        }
        (y, ev)
    }
}
fn post_newtonian() -> Vec<Row> {
    let hs: Vec<_> = [
        (0.2, 300.0, 100.0),
        (0.6, 100.0, 250.0),
        (0.9, 30.0, 1000.0),
    ]
    .into_iter()
    .map(|(e, orbits, cc)| {
        std::thread::spawn(move || {
            C2.with(|c| c.set(cc));
            let mut out = vec![];
            let t_end = 2.0 * std::f64::consts::PI * (orbits + 0.3);
            let y0 = pn0(e);
            let y0d = y0.map(Dd::cst);
            // reference: Gauss-Legendre 24 in double-double would be slow; DOP853 at 1e-19, checked against extrapolation
            let mut o = Opts::tol(1e-18);
            o.atol = 1e-20;
            let rf = land(
                adaptive(&DOP853, pn_rhs::<Dd>, y0d, t_end, o, |_| false, |_, _| {}),
                t_end,
                pn_rhs,
            );
            let mut b = Midpoint::new(pn_rhs::<Dd>);
            let rf2 = land(
                gbs(&mut b, y0d, t_end, o, 16, |_, s| s, |_| false, |_, _| {}),
                t_end,
                pn_rhs,
            );
            let case = format!("1PN pair e={e} GM/ac2={}; {orbits} orbits", 1.0 / cc);
            println!(
                "{case}: two references agree to {:.1e}",
                (0..4)
                    .map(|i| (rf[i] - rf2[i]).val().powi(2))
                    .sum::<f64>()
                    .sqrt()
            );
            let e0 = pn_energy(&y0);
            let mut push =
                |m: &str, set: String, y: [f64; 8], ev: u64, st: u64, tr: Option<[Dd; 8]>| {
                    let d = |y: &[f64; 8]| {
                        (0..4)
                            .map(|i| (rf[i] - Dd::cst(y[i])).val().powi(2))
                            .sum::<f64>()
                            .sqrt()
                    };
                    out.push(Row {
                        case: case.clone(),
                        method: m.into(),
                        set,
                        evals: ev as f64,
                        steps: st,
                        err: d(&y),
                        trunc: tr.map(|t| d(&t.map(|v| v.hi))).unwrap_or(f64::NAN),
                        de: ((pn_energy(&y) - e0) / e0).abs(),
                        dl: f64::NAN,
                    });
                };
            for (name, w) in [
                ("Leapfrog with implicit kick (the kit)", vec![1.0]),
                (
                    "Yoshida 4 with implicit kick (the kit)",
                    compositions()[1].w.clone(),
                ),
                ("Suzuki 4 with implicit kick", compositions()[2].w.clone()),
                ("Kahan-Li 8 with implicit kick", compositions()[5].w.clone()),
            ] {
                for per in [100.0, 300.0, 1000.0, 3000.0] {
                    let n = (per / w.len() as f64 * (orbits + 0.3)).ceil() as usize;
                    let h = t_end / n as f64;
                    let (mut y, mut ev) = (y0, 0);
                    for _ in 0..n {
                        for c in &w {
                            kit_pn_step(&mut y, c * h, &mut ev);
                        }
                    }
                    push(name, format!("{per} substeps/orbit"), y, ev, n as u64, None);
                }
            }
            for tol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
                for tb in [&DP54, &DOP853, &VERN9] {
                    let r = adaptive(
                        tb,
                        pn_rhs::<f64>,
                        y0,
                        t_end,
                        Opts::tol(tol),
                        |_| false,
                        |_, _| {},
                    );
                    let d = replay(tb, pn_rhs::<Dd>, y0d, &r.hs);
                    push(
                        tb.name,
                        format!("rtol {tol:e}"),
                        r.y,
                        r.evals,
                        r.steps,
                        Some(d),
                    );
                }
                let mut b = Midpoint::new(pn_rhs::<f64>);
                let r = gbs(
                    &mut b,
                    y0,
                    t_end,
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
                    r.steps,
                    None,
                );
                let mut y = [0.0; 14];
                y[..8].copy_from_slice(&y0);
                y[8..12].copy_from_slice(&y0[4..]);
                let ke: f64 = (0..4)
                    .map(|i| 0.5 * GM[i / 2] * y0[4 + i] * y0[4 + i])
                    .sum();
                y[13] = GM[0] * GM[1] / (1.0 - e) - ke;
                let r = gbs(
                    &mut Gar,
                    y,
                    t_end,
                    Opts::tol(tol),
                    12,
                    |y, _| y[12],
                    |_| false,
                    |_, _| {},
                );
                let mut z = [0.0; 8];
                z.copy_from_slice(&r.y[..8]);
                push(
                    "Log-Hamiltonian; auxiliary velocity; extrapolation",
                    format!("rtol {tol:e}"),
                    z,
                    r.evals,
                    r.steps,
                    None,
                );
            }
            for s in [4usize, 6] {
                let g = Gauss::<f64>::new(s);
                for per in [12.0, 25.0, 50.0, 100.0, 200.0] {
                    let n = (per * (orbits + 0.3)).ceil() as usize;
                    let r = g.run(pn_rhs::<f64>, y0, t_end / n as f64, n, 1e-16);
                    push(
                        &format!("Gauss-Legendre {} (implicit); compensated", 2 * s),
                        format!("{per} steps/orbit"),
                        r.y,
                        r.evals,
                        r.steps,
                        None,
                    );
                }
            }
            out
        })
    })
    .collect();
    hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    use srkit_core::Vec3;
    /// The two-body copy here is srkit-gravity's EIH force, and its implicit step is the kit's own.
    #[test]
    fn one_pn_is_the_kits() {
        use srkit_gravity::nbody::*;
        let y0 = pn0(0.6);
        let b: Vec<Body> = (0..2)
            .map(|i| {
                Body::new(
                    GM[i],
                    Vec3::new(y0[2 * i], y0[2 * i + 1], 0.0),
                    Vec3::new(y0[4 + 2 * i], y0[5 + 2 * i], 0.0),
                )
            })
            .collect();
        let mut s = System::new(Params::newtonian(1.0, c2().sqrt()).with_1pn(), b);
        s.run(0.01, 200, Scheme::Leapfrog);
        let (mut y, mut ev) = (y0, 0);
        for _ in 0..200 {
            kit_pn_step(&mut y, 0.01, &mut ev);
        }
        for i in 0..2 {
            assert!(
                (s.bodies[i].x.x - y[2 * i]).abs() < 1e-12
                    && (s.bodies[i].x.y - y[2 * i + 1]).abs() < 1e-12,
                "{:?} {y:?}",
                s.bodies[i]
            );
        }
        println!("{} evaluations a step", ev as f64 / 200.0);
    }
}

fn main() {
    std::fs::create_dir_all("results").unwrap();
    let t = std::thread::spawn(two_body);
    let p = std::thread::spawn(pythagorean);
    let q = std::thread::spawn(post_newtonian);
    let mut v = t.join().unwrap();
    v.extend(p.join().unwrap());
    v.extend(q.join().unwrap());
    std::fs::write("results/orbits.csv", rows_to_csv(&v)).unwrap();
}
