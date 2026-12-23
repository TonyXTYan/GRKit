//! Light delay near c: where a light cone meets a circling body, and a ride's worldline (SRKit's `Segment::recv`,
//! `send` and `Trip::light_cone_tau`), by every bracketing method, plus two steps taken from the physics:
//!
//! * tangent: replace the worldline at `t` by its tangent, and solve the light cone of that straight line exactly.
//!   With `s = t − t_E`, `w = x − x_E`, the step `u` solves `(1 − v²)u² + 2(s − w·v)u + (s² − w²) = 0`;
//! * closed form: on constant proper acceleration the cone condition is a quadratic in `e^{rapidity}`.
use numerics_bench::roots::*;
use numerics_bench::util::*;
use srkit_core::segment::{Hyperbolic, Steered};
use srkit_core::trip::Trip;
use srkit_core::{Event, Segment, Vec3};

const N: usize = 1_000_000;

/// The step to the light cone of the tangent line, for a receiver (`sg = 1`) or an emitter (`sg = −1`).
/// `s = t − t_E`, `r = |w|`, `wv = w·v`, `ig2 = 1 − v²`. Returned as the slope that makes `t − f/slope` that step.
fn tangent_slope(f: f64, s: f64, r: f64, wv: f64, ig2: f64, sg: f64) -> f64 {
    // C = s² − r² = (s − r)(s + r); f = s − r (receive) or s + r (send), so C = f · (s ± r)
    let c = f * (s + sg * r);
    let b = s - wv;
    let disc = (b * b - ig2 * c).max(0.0).sqrt();
    // receive: the later root; send: the earlier one
    let u = if sg > 0.0 {
        if b > 0.0 {
            -c / (b + disc)
        } else {
            (disc - b) / ig2
        }
    } else if b < 0.0 {
        -c / (b - disc)
    } else {
        (-b - disc) / ig2
    };
    -f / u
}

struct Circ {
    beta: f64,
    ph: f64,
    x: f64,
    z: f64,
    sg: f64,
}
impl Circ {
    /// radius 1, omega = beta, event at (x, 0, z), time 0
    fn eval(&self, t: f64, tangent: bool) -> (f64, f64) {
        let (s, c) = (
            libm::sin(self.ph + self.beta * t),
            libm::cos(self.ph + self.beta * t),
        );
        let dx = c - self.x;
        let r = libm::sqrt(dx * dx + s * s + self.z * self.z);
        // (cos)' · dx + (sin)' · s
        let wv = self.beta * (-s * dx + c * s);
        let f = if self.sg > 0.0 { t - r } else { t + r };
        if tangent {
            (
                f,
                tangent_slope(f, t, r, wv, (1.0 - self.beta) * (1.0 + self.beta), self.sg),
            )
        } else {
            (f, 1.0 - self.sg * if r > 0.0 { wv / r } else { 0.0 })
        }
    }
    /// SRKit's bracket: from the event's own time, doubling the light-time there.
    fn bracket(&self) -> (f64, f64, f64, u32) {
        let r0 = self.eval(0.0, false).0.abs();
        let mut step = 2.0 * r0;
        let mut n = 2;
        while self.eval(self.sg * step, false).0 * self.sg < 0.0 {
            step *= 2.0;
            n += 1;
        }
        if self.sg > 0.0 {
            (0.0, step, r0, n)
        } else {
            (-step, 0.0, -r0, n)
        }
    }
}
fn random_circ(g: &mut Rng, beta: f64, i: usize) -> Circ {
    let x = if i % 2 == 0 {
        g.lg(-3.0, 3.0)
    } else {
        1.0 + g.lg(-6.0, 0.0) * if i % 4 == 1 { 1.0 } else { -1.0 }
    };
    let z = if i % 3 == 0 { 0.0 } else { g.lg(-6.0, 1.0) };
    Circ {
        beta,
        ph: g.r(0.0, 6.283185307179586),
        x,
        z,
        sg: if i % 5 < 3 { 1.0 } else { -1.0 },
    }
}
fn run_circ(c: &Circ, m: Method, tangent: bool) -> (f64, u32) {
    let (lo, hi, guess, _) = c.bracket();
    let mut n = 0u32;
    let t = solve(
        m,
        |t| {
            n += 1;
            c.eval(t, tangent)
        },
        lo,
        hi,
        guess,
    );
    (t, n)
}
/// Truth: MPFR at 160 bits from the same inputs, by Newton from the bisected answer. Also the slope there.
fn truth_circ(c: &Circ, t0: f64) -> (Mp, f64) {
    let p = 160;
    let (b, ph, x, z) = (mp(p, c.beta), mp(p, c.ph), mp(p, c.x), mp(p, c.z));
    let mut t = mp(p, t0);
    let mut sl = 0.0;
    for _ in 0..6 {
        let a = Mp::with_val(p, &b * &t) + &ph;
        let (s, co) = a.sin_cos(mp(p, 0.0));
        let dx = Mp::with_val(p, &co - &x);
        let r = (Mp::with_val(p, &dx * &dx) + Mp::with_val(p, &s * &s) + Mp::with_val(p, &z * &z))
            .sqrt();
        let wv = (Mp::with_val(p, &co * &s) - Mp::with_val(p, &s * &dx)) * &b;
        let (f, d): (Mp, Mp) = if c.sg > 0.0 {
            (Mp::with_val(p, &t - &r), 1.0 - wv / &r)
        } else {
            (Mp::with_val(p, &t + &r), 1.0 + wv / &r)
        };
        sl = d.to_f64();
        t -= f / d;
    }
    (t, sl)
}

fn labels() -> Vec<(String, Method, bool)> {
    let mut v: Vec<(String, Method, bool)> = Method::ALL
        .iter()
        .map(|m| (m.name().to_string(), *m, false))
        .collect();
    v.push((
        "Tangent-line cone in a bracket, minmax guard".into(),
        Method::NewtonMinmax,
        true,
    ));
    v.push((
        "Tangent-line cone in a bracket, halving guard".into(),
        Method::Rtsafe,
        true,
    ));
    v
}

fn circles(out: &mut Vec<String>) {
    let betas = [0.5, 0.9, 0.99, 0.999, 0.9999, 1.0 - 1e-6];
    let hs: Vec<_> = betas
        .iter()
        .enumerate()
        .map(|(k, &beta)| {
            std::thread::spawn(move || {
                let lab = labels();
                let mut tl: Vec<Tally> = vec![Tally::default(); lab.len()];
                let mut g = Rng::new(k as u64 + 1);
                for i in 0..N / 5 {
                    let c = random_circ(&mut g, beta, i);
                    let good = run_circ(&c, Method::Bisect, false).0;
                    let tr = (i % 200 == 0).then(|| truth_circ(&c, good));
                    for (j, (_, m, tan)) in lab.iter().enumerate() {
                        let (t, n) = run_circ(&c, *m, *tan);
                        tl[j].evals.push(n);
                        if !((t - good).abs() <= 1e-9 * good.abs().max(1.0)) {
                            tl[j].wrong += 1;
                        }
                        if let Some((tt, sl)) = &tr {
                            // error in units of the best attainable: an ulp of the largest term, over the slope
                            let e = Mp::with_val(160, tt - t).to_f64().abs();
                            let unit = f64::EPSILON * t.abs().max(c.x.abs()).max(1.0) / sl;
                            tl[j].errs.push(e / unit);
                        }
                    }
                }
                lab.iter()
                    .zip(&tl)
                    .map(|(l, t)| {
                        format!(
                            "circle,{beta},\"{}\",{:.3},{},{},{},{},{:.2}",
                            l.0,
                            t.mean(),
                            t.q(0.999),
                            t.max(),
                            t.wrong,
                            t.evals.len(),
                            t.err_max()
                        )
                    })
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for h in hs {
        out.extend(h.join().unwrap());
    }
}

/// Hill climbing on each method's own evaluation count: the worst case it can be driven to.
fn adversary(out: &mut Vec<String>) {
    let lab = labels();
    let lab = std::sync::Arc::new(lab);
    let next = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let hs: Vec<_> = (0..4).map(|_| { let (lab, next) = (lab.clone(), next.clone()); std::thread::spawn(move || {
        let mut o = vec![];
        loop {
            let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if j >= lab.len() { return o; }
            let (name, m, tan) = &lab[j];
            let mut g = Rng::new(77);
            let (mut worst, mut wrong, mut tried, mut at) = (0, 0u64, 0u64, (0.0, 0.0, 0.0, 0.0));
            for i in 0..3000 {
                let b0 = 1.0 - g.lg(-9.0, -0.05);
                let mut p = random_circ(&mut g, b0, i);
                let mut np = run_circ(&p, *m, *tan).1;
                for _ in 0..200 {
                    let mut q = Circ { ..p };
                    let k = (g.u() * 4.0) as usize;
                    let d = g.lg(-8.0, -1.0) * (g.u() - 0.5);
                    match k { 0 => q.beta = 1.0 - (1.0 - q.beta) * (1.0 + d), 1 => q.ph += d, 2 => q.x *= 1.0 + d, _ => q.z *= 1.0 + d }
                    let (t, n) = run_circ(&q, *m, *tan);
                    tried += 1;
                    let f = q.eval(t, false);
                    if f.0.abs() > 1e-9 * t.abs().max(1.0) { wrong += 1; }
                    if n >= np { p = q; np = n; }
                }
                if np > worst { worst = np; at = (p.beta, p.ph, p.x, p.z); }
            }
            o.push(format!("circle-adversary,climb,\"{name}\",,,{worst},{wrong},{tried}, at beta={:?} ph={:?} x={:?} z={:?}", at.0, at.1, at.2, at.3));
        }
    })}).collect();
    for h in hs {
        out.extend(h.join().unwrap());
    }
}

/// A ride's light cone off its line of flight, in proper time.
fn trips(out: &mut Vec<String>) {
    let cases = [
        (10.0, 1.03, false),
        (10.0, 1.03, true),
        (30.0, 1.03, true),
        (25000.0, 1.03, false),
    ];
    let hs: Vec<_> = cases
        .into_iter()
        .map(|(d, a, rt)| {
            std::thread::spawn(move || {
                let tr = Trip::new(d, a, f64::INFINITY, 0, rt).unwrap();
                let mut lab = labels();
                lab.push((
                    "Closed form on each burn (bracket the leg, then one quadratic)".into(),
                    Method::Bisect,
                    false,
                ));
                let mut tl: Vec<Tally> = vec![Tally::default(); lab.len()];
                let mut g = Rng(88172645463325252); // the stream of the fault's own search
                for i in 0..N {
                    let (al, ac, t) = (g.r(-0.5, 1.5) * d, g.r(0.0, 1.5) * d, g.r(-1.0, 2.0) * d);
                    if i % 5 != 0 && i > 200_000 {
                        continue;
                    }
                    let send = i % 2 == 1;
                    let sg = if send { -1.0 } else { 1.0 };
                    let line = |tt: f64| {
                        let x = tr.tau_of_u(tt - al);
                        let y = tr.tau_of_v(tt + al);
                        if send {
                            x.min(y)
                        } else {
                            x.max(y)
                        }
                    };
                    let near = line(t);
                    let (lo, hi) = if send {
                        (line(t - ac), near)
                    } else {
                        (near, line(t + ac))
                    };
                    let eval = |tau: f64, tan: bool| {
                        let s = tr.state(tau);
                        let r = libm::hypot(al - s.x, ac);
                        let phi = s.dir * s.phi;
                        let f = s.t - sg * r - t;
                        if !tan {
                            return (f, libm::cosh(phi) - sg * (s.x - al) * libm::sinh(phi) / r);
                        }
                        let v = libm::tanh(phi);
                        let ig = 1.0 / libm::cosh(phi);
                        // slope per coordinate time, then per proper time
                        (
                            f,
                            tangent_slope(f, s.t - t, r, (s.x - al) * v, ig * ig, sg) / ig,
                        )
                    };
                    let good = {
                        let mut a = lo;
                        let mut b = hi;
                        for _ in 0..200 {
                            let m = 0.5 * (a + b);
                            if !(m > a && m < b) {
                                break;
                            }
                            if eval(m, false).0 > 0.0 {
                                b = m
                            } else {
                                a = m
                            }
                        }
                        0.5 * (a + b)
                    };
                    for (j, (_, m, tan)) in lab.iter().enumerate() {
                        let mut n = 0u32;
                        let tau = if j + 1 < lab.len() {
                            solve(
                                *m,
                                |x| {
                                    n += 1;
                                    eval(x, *tan)
                                },
                                lo,
                                hi,
                                near,
                            )
                        } else {
                            let (v, k) = trip_closed(&tr, d, a, rt, t, al, ac, send, lo, hi, &eval);
                            n = k;
                            v
                        };
                        tl[j].evals.push(n);
                        let f = eval(tau, false).0;
                        if !(f.abs() <= 1e-6 * d) {
                            tl[j].wrong += 1;
                        }
                        tl[j]
                            .errs
                            .push((tau - good).abs() / good.abs().max(1.0) / f64::EPSILON);
                    }
                }
                lab.iter()
                    .zip(&tl)
                    .map(|(l, t)| {
                        format!(
                            "ride,d={d} return={rt},\"{}\",{:.3},{},{},{},{},{:.2}",
                            l.0,
                            t.mean(),
                            t.q(0.999),
                            t.max(),
                            t.wrong,
                            t.evals.len(),
                            t.err_max()
                        )
                    })
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for h in hs {
        out.extend(h.join().unwrap());
    }
}

/// The ride is four (or eight) hyperbolic pieces; find the piece by the sign of `f` at the joins, then SRKit's own
/// `Hyperbolic::cone_closed_form` there, and one Newton step in proper time to finish.
fn trip_closed(
    tr: &Trip,
    d: f64,
    a: f64,
    rt: bool,
    t: f64,
    al: f64,
    ac: f64,
    send: bool,
    lo: f64,
    hi: f64,
    eval: &dyn Fn(f64, bool) -> (f64, f64),
) -> (f64, u32) {
    let n_pieces = if rt { 4 } else { 2 };
    let ta = tr.leg.ta;
    let mut n = 0;
    let mut k = 0;
    // joins inside (lo, hi) only
    while k + 1 < n_pieces {
        let j = (k + 1) as f64 * ta;
        if j <= lo {
            k += 1;
            continue;
        }
        if j >= hi {
            break;
        }
        n += 1;
        if eval(j, false).0 <= 0.0 {
            k += 1
        } else {
            break;
        }
    }
    let e = Event::new(t, Vec3::new(al, ac, 0.0));
    let half = 0.5 * d;
    // piece k starts at proper time k·ta with rapidity 0 or ± the peak
    let phc = tr.leg.phc;
    let th = libm::sinh(phc) / a;
    let (x0, n0, phi0) = match k {
        0 => (0.0, 1.0, 0.0),
        1 => (half, -1.0, -phc),
        2 => (d, -1.0, 0.0),
        _ => (half, 1.0, -phc),
    };
    let h = Hyperbolic::new(
        k as f64 * th,
        f64::INFINITY,
        Vec3::new(x0, 0.0, 0.0),
        Vec3::new(n0, 0.0, 0.0),
        a,
        phi0,
    );
    n += 1; // the quadratic: about one state evaluation's work
    let mut tau = match h.cone_closed_form(e, send) {
        Some(tc) => {
            let sh = a * (tc - k as f64 * th) + libm::sinh(phi0);
            k as f64 * ta + (libm::asinh(sh) - phi0) / a
        }
        None => f64::NAN,
    };
    // before launch and after arrival the body is at rest: the sign test above leaves the ends to this
    let end = n_pieces as f64 * ta;
    if !(tau >= 0.0 && tau <= end) || tau.is_nan() {
        let x_end = if rt { 0.0 } else { d };
        let r0 = libm::hypot(al, ac);
        let r1 = libm::hypot(al - x_end, ac);
        let sg = if send { -1.0 } else { 1.0 };
        let t0 = t + sg * r0;
        let t1 = t + sg * r1;
        tau = if t0 < 0.0 { t0 } else { end + (t1 - tr.t_end) };
        return (tau, n);
    }
    n += 1;
    let (f, s) = eval(tau, false);
    (tau - f / s, n)
}

/// Thrust at an angle: SRKit searches; the same quadratic holds with four-vectors.
fn steered(out: &mut Vec<String>) {
    let b0s = [0.0, 0.9, 0.999];
    let hs: Vec<_> = b0s
        .into_iter()
        .map(|b0| {
            std::thread::spawn(move || {
                let lab = labels();
                let mut tl: Vec<Tally> = vec![Tally::default(); lab.len() + 1];
                let mut g = Rng::new(5);
                for i in 0..200_000 {
                    let mut unit = || loop {
                        let v = Vec3::new(g.r(-1., 1.), g.r(-1., 1.), g.r(-1., 1.));
                        let n = v.norm();
                        if n < 1.0 && n > 0.01 {
                            return v * (1.0 / n);
                        }
                    };
                    let (v0, th, dir) = (unit() * b0, unit(), unit());
                    let st = Steered::new(0.0, 1e9, Vec3::ZERO, v0, th, 1.0).unwrap();
                    let seg = Segment::Steered(st);
                    let e = Event::new(g.r(-2.0, 2.0), dir * g.r(0.0, 5.0));
                    let send = i % 2 == 1;
                    let sg = if send { -1.0 } else { 1.0 };
                    let eval = |t: f64, tan: bool| {
                        let s = seg.at(t);
                        let w = s.x - e.x;
                        let r = w.norm();
                        let wv = w.dot(s.v);
                        let f = t - e.t - sg * r;
                        if tan {
                            let g2 = (1.0 - s.v.norm_squared()).max(1e-300);
                            (f, tangent_slope(f, t - e.t, r, wv, g2, sg))
                        } else {
                            (f, 1.0 - sg * wv / r)
                        }
                    };
                    let (lo, hi) = if send {
                        (0.0, e.t)
                    } else {
                        {
                            // SRKit's own search for an end: double the light-time until the light has arrived
                            let lo = e.t.max(0.0);
                            let mut st = 2.0 * seg.at(lo).x.dist(e.x);
                            while eval(lo + st, false).0 < 0.0 && st < 1e9 {
                                st *= 2.0;
                            }
                            (lo, lo + st)
                        }
                    };
                    // beyond the ship's horizon the light never arrives; SRKit asks that first, in closed form
                    if !send && seg.horizon_margin(e, false).is_some_and(|m| m <= 0.0) {
                        continue;
                    }
                    if !(hi > lo) || eval(lo, false).0 >= 0.0 || eval(hi, false).0 <= 0.0 {
                        continue;
                    }
                    let guess = if send {
                        hi - e.x.dist(seg.at(hi).x)
                    } else {
                        lo + seg.at(lo).x.dist(e.x)
                    };
                    for (j, (_, m, tan)) in lab.iter().enumerate() {
                        let mut n = 0u32;
                        let t = solve(
                            *m,
                            |x| {
                                n += 1;
                                eval(x, *tan)
                            },
                            lo,
                            hi,
                            guess,
                        );
                        tl[j].evals.push(n);
                        if !(eval(t, false).0.abs() <= 1e-9 * t.abs().max(1.0)) {
                            tl[j].wrong += 1;
                        }
                        tl[j]
                            .errs
                            .push(eval(t, false).0.abs() / (f64::EPSILON * t.abs().max(1.0)));
                    }
                    let t = {
                        let t = steered_closed(&st, e, send);
                        let (f, s) = eval(t, false);
                        t - f / s
                    };
                    let k = lab.len();
                    tl[k].evals.push(2);
                    if !(eval(t, false).0.abs() <= 1e-9 * t.abs().max(1.0)) {
                        tl[k].wrong += 1;
                    }
                    tl[k]
                        .errs
                        .push(eval(t, false).0.abs() / (f64::EPSILON * t.abs().max(1.0)));
                }
                let mut names: Vec<String> = lab.iter().map(|l| l.0.clone()).collect();
                names.push("Closed form (one quadratic, one Newton step)".into());
                names
                    .iter()
                    .zip(&tl)
                    .map(|(l, t)| {
                        format!(
                            "steered,beta0={b0},\"{l}\",{:.3},{},{},{},{},{:.2}",
                            t.mean(),
                            t.q(0.999),
                            t.max(),
                            t.wrong,
                            t.evals.len(),
                            t.err_max()
                        )
                    })
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    for h in hs {
        out.extend(h.join().unwrap());
    }
}
/// `P (cosh w − 1) + Q sinh w = M` with `P = 2/α² + 2 D·N/α`, `Q = 2 D·U₀/α`, `M = D·D`, `D = E − X₀` (signature −+++):
/// SRKit's `Hyperbolic::cone_closed_form` with the thrust and velocity four-vectors in place of a line.
fn steered_closed(g: &Steered, e: Event, past: bool) -> f64 {
    let a = g.alpha;
    let dt = e.t - g.t0;
    let dx = e.x - g.p0;
    let m = dx.norm_squared() - dt * dt;
    let p = 2.0 / (a * a) + 2.0 * (dx.dot(g.ns) - dt * g.nt) / a;
    let q = 2.0 * (dx.dot(g.u0) - dt * g.gamma0) / a;
    let (qa, qb, qc) = (p + q, -2.0 * (m + p), p - q);
    let disc = (qb * qb - 4.0 * qa * qc).max(0.0);
    let big = -0.5 * (qb + libm::copysign(disc.sqrt(), qb));
    let mut best = f64::NAN;
    for y in [big / qa, qc / big] {
        if !(y > 0.0 && y.is_finite()) {
            continue;
        }
        let w = libm::log(y);
        let t = g.t0 + 0.5 * (g.plus * libm::expm1(w) - g.minus * libm::expm1(-w)) / a;
        if (past && t > e.t) || (!past && t < e.t) {
            continue;
        }
        if !((best - e.t).abs() <= (t - e.t).abs()) {
            best = t;
        }
    }
    best
}

fn main() {
    let mut out =
        vec!["case,parameter,method,mean evals,p99.9,max,wrong,cases,worst error".to_string()];
    circles(&mut out);
    trips(&mut out);
    steered(&mut out);
    adversary(&mut out);
    std::fs::create_dir_all("results").unwrap();
    std::fs::write("results/roots_light.csv", out.join("\n") + "\n").unwrap();
    // the cases on record
    let e = Event::new(0.0, Vec3::new(368.00523426516156, 0.0, 0.0));
    let s = Segment::circular(
        0.0,
        1e9,
        Vec3::ZERO,
        1.0,
        0.8669277918189535,
        Vec3::X,
        Vec3::Y,
        2.3593740035108235,
    );
    println!(
        "recorded circle on SRKit main: {:?}",
        s.recv(e, f64::NEG_INFINITY, f64::INFINITY)
    );
    println!("{}", out.join("\n"));
}
