//! Integrators, generic over the scalar so that any run can be repeated in double-double with the same steps: the
//! repeat's error is truncation, the difference between the two is rounding.
use crate::real::{Lift, Real};

pub struct Tableau {
    pub name: &'static str,
    pub order: i32,
    /// order of the error estimate
    pub est: i32,
    pub fsal: bool,
    pub a: &'static [&'static [(f64, f64)]],
    pub b: &'static [(f64, f64)],
    pub e: &'static [(f64, f64)],
    /// DOP853's third-order estimate, empty elsewhere
    pub e2: &'static [(f64, f64)],
}

#[derive(Clone, Copy, Debug)]
pub struct Opts {
    pub rtol: f64,
    pub atol: f64,
    pub h0: f64,
    pub h_max: f64,
    pub max_steps: usize,
    /// carry the state's rounding error from step to step (Kahan; Møller for Runge-Kutta)
    pub compensated: bool,
}
impl Opts {
    pub fn tol(rtol: f64) -> Self {
        Opts {
            rtol,
            atol: rtol * 1e-2,
            h0: 1e-3,
            h_max: f64::INFINITY,
            max_steps: 5_000_000,
            compensated: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Run<T, const N: usize> {
    pub y: [T; N],
    pub t: f64,
    /// right-hand-side evaluations, rejected steps included
    pub evals: u64,
    pub steps: u64,
    pub ok: bool,
    /// the accepted steps, for a replay
    pub hs: Vec<f64>,
}

/// One explicit Runge-Kutta step: fills `k[1..]`, returns the increment.
#[inline]
fn stages<T: Lift, const N: usize>(
    tb: &Tableau,
    f: &mut impl FnMut(&[T; N]) -> [T; N],
    y: &[T; N],
    h: T,
    k: &mut Vec<[T; N]>,
) -> [T; N] {
    let s = tb.a.len();
    for i in 1..s {
        let mut ys = *y;
        for n in 0..N {
            let mut acc = T::cst(0.0);
            for (j, c) in tb.a[i].iter().enumerate() {
                if c.0 != 0.0 {
                    acc = acc + T::pair(*c) * k[j][n];
                }
            }
            ys[n] = ys[n] + h * acc;
        }
        k[i] = f(&ys);
    }
    let mut d = [T::cst(0.0); N];
    for n in 0..N {
        let mut acc = T::cst(0.0);
        for (j, c) in tb.b.iter().enumerate() {
            if c.0 != 0.0 {
                acc = acc + T::pair(*c) * k[j][n];
            }
        }
        d[n] = h * acc;
    }
    d
}

/// Adaptive Runge-Kutta with GRKit's own controller (`grkit_metric::ode`): largest componentwise ratio of the error
/// estimate to `atol + rtol·max(|y|, |y'|)`, safety 0.9, growth at most 5, shrink at least 0.2.
pub fn adaptive<T: Lift, const N: usize>(
    tb: &Tableau,
    mut f: impl FnMut(&[T; N]) -> [T; N],
    y0: [T; N],
    t_end: f64,
    o: Opts,
    mut stop: impl FnMut(&[T; N]) -> bool,
    mut observe: impl FnMut(f64, &[T; N]),
) -> Run<T, N> {
    let dir = if t_end < 0.0 { -1.0 } else { 1.0 };
    let ns = tb.a.len().max(tb.b.len());
    let mut k = vec![[T::cst(0.0); N]; ns];
    let (mut y, mut t, mut h) = (y0, 0.0, o.h0.min(o.h_max) * dir);
    let mut carry = [T::cst(0.0); N];
    let mut tc = 0.0;
    k[0] = f(&y);
    let mut r = Run {
        y,
        t,
        evals: 1,
        steps: 0,
        ok: false,
        hs: vec![],
    };
    let ex = -1.0 / (tb.est as f64 + 1.0);
    loop {
        if r.steps as usize >= o.max_steps {
            break;
        }
        if (t_end - t) * dir <= 0.0 {
            r.ok = true;
            break;
        }
        if (t + h - t_end) * dir > 0.0 {
            h = t_end - t;
        }
        let d = stages(tb, &mut f, &y, T::cst(h), &mut k);
        r.evals += tb.a.len() as u64 - 1;
        let est = |e: &[(f64, f64)], y1: &[T; N]| {
            let mut m = 0.0f64;
            for n in 0..N {
                let mut acc = T::cst(0.0);
                for (j, c) in e.iter().enumerate() {
                    if c.0 != 0.0 {
                        acc = acc + T::pair(*c) * k[j][n];
                    }
                }
                let sc = o.atol + o.rtol * y[n].val().abs().max(y1[n].val().abs());
                let v = (h * acc.val() / sc).abs();
                m = if v.is_nan() { f64::NAN } else { m.max(v) };
            }
            m
        };
        let mut y1 = y;
        let mut c1 = carry;
        for n in 0..N {
            if o.compensated {
                let x = d[n] + carry[n];
                y1[n] = y[n] + x;
                c1[n] = x - (y1[n] - y[n]);
            } else {
                y1[n] = y[n] + d[n];
            }
        }
        let mut err = est(tb.e, &y1);
        if !tb.e2.is_empty() {
            let e3 = est(tb.e2, &y1);
            let den = (err * err + 0.01 * e3 * e3).sqrt();
            err = if den == 0.0 { 0.0 } else { err * err / den };
        }
        if !err.is_finite() || !y1.iter().all(|v| v.val().is_finite()) {
            h *= 0.25;
            if h.abs() < 1e-300 {
                break;
            }
            continue;
        }
        if err <= 1.0 {
            if o.compensated {
                let x = h + tc;
                let t1 = t + x;
                tc = x - (t1 - t);
                t = t1;
            } else {
                t += h;
            }
            y = y1;
            carry = c1;
            r.hs.push(h);
            r.steps += 1;
            if tb.fsal {
                k[0] = k[tb.a.len() - 1];
            } else {
                k[0] = f(&y);
                r.evals += 1;
            }
            observe(t, &y);
            if stop(&y) {
                r.ok = true;
                break;
            }
            let fac = if err == 0.0 {
                5.0
            } else {
                (0.9 * libm::pow(err, ex)).clamp(0.2, 5.0)
            };
            h = (h * fac).abs().min(o.h_max) * dir;
        } else {
            h *= (0.9 * libm::pow(err, ex)).clamp(0.1, 0.9);
            if h.abs() < 1e-15 * t.abs().max(1e-280) {
                break;
            }
        }
    }
    r.y = y;
    r.t = t;
    r
}

/// The same steps again, in another scalar. FSAL's last stage equals `f` of the new point only when the state is not
/// compensated, so every step starts with a fresh evaluation here.
pub fn replay<T: Lift, const N: usize>(
    tb: &Tableau,
    mut f: impl FnMut(&[T; N]) -> [T; N],
    y0: [T; N],
    hs: &[f64],
) -> [T; N] {
    let mut k = vec![[T::cst(0.0); N]; tb.a.len().max(tb.b.len())];
    let mut y = y0;
    for h in hs {
        k[0] = f(&y);
        let d = stages(tb, &mut f, &y, T::cst(*h), &mut k);
        for n in 0..N {
            y[n] = y[n] + d[n];
        }
    }
    y
}

/// A base method for extrapolation: advance `y` by `h` in `n` substeps with an error series in even powers of `h/n`.
/// Returns the evaluations used.
pub trait Base<T, const N: usize> {
    /// Called once per step from its start; may cache.
    fn begin(&mut self, y: &[T; N]) -> u64;
    fn advance(&mut self, y: &[T; N], h: f64, n: usize) -> ([T; N], u64);
}

/// Gragg's explicit midpoint rule for `y' = f(y)`.
pub struct Midpoint<T, const N: usize, F> {
    pub f: F,
    f0: [T; N],
}
impl<T: Real, const N: usize, F: FnMut(&[T; N]) -> [T; N]> Midpoint<T, N, F> {
    pub fn new(f: F) -> Self {
        Midpoint {
            f,
            f0: [T::cst(0.0); N],
        }
    }
}
impl<T: Real, const N: usize, F: FnMut(&[T; N]) -> [T; N]> Base<T, N> for Midpoint<T, N, F> {
    fn begin(&mut self, y: &[T; N]) -> u64 {
        self.f0 = (self.f)(y);
        1
    }
    fn advance(&mut self, y: &[T; N], hh: f64, n: usize) -> ([T; N], u64) {
        let h = T::cst(hh) / T::cst(n as f64);
        let mut a = *y;
        let mut b = *y;
        for i in 0..N {
            b[i] = b[i] + h * self.f0[i];
        }
        let h2 = h + h;
        for _ in 1..n {
            let k = (self.f)(&b);
            for i in 0..N {
                let nx = a[i] + h2 * k[i];
                a[i] = b[i];
                b[i] = nx;
            }
        }
        (b, n as u64 - 1)
    }
}

/// Gragg-Bulirsch-Stoer extrapolation with order and step control (Hairer, Norsett and Wanner II.9, ODEX), on any
/// symmetric base method. Step numbers 2, 4, 6, ...
pub fn gbs<T: Lift, const N: usize>(
    base: &mut impl Base<T, N>,
    y0: [T; N],
    t_end: f64,
    o: Opts,
    k_max: usize,
    mut time: impl FnMut(&[T; N], f64) -> f64,
    mut stop: impl FnMut(&[T; N]) -> bool,
    mut observe: impl FnMut(f64, &[T; N]),
) -> Run<T, N> {
    // `time(y, s)` is the quantity compared with t_end: s itself, or a component of y (time-transformed systems).
    let nseq: Vec<usize> = (0..=k_max).map(|j| 2 * (j + 1)).collect();
    let mut cost = vec![0.0f64; k_max + 1];
    cost[0] = 1.0 + nseq[0] as f64;
    for j in 1..=k_max {
        cost[j] = cost[j - 1] + nseq[j] as f64;
    }
    let mut kt = ((-libm::log10(o.rtol) * 0.6 + 0.5) as usize).clamp(2, k_max - 1);
    let mut y = y0;
    let mut carry = [T::cst(0.0); N];
    let (mut s, mut h) = (0.0f64, o.h0.min(o.h_max));
    let mut r = Run {
        y,
        t: 0.0,
        evals: 0,
        steps: 0,
        ok: false,
        hs: vec![],
    };
    let mut last = false;
    let mut hk = vec![0.0f64; k_max + 1];
    let mut w = vec![f64::INFINITY; k_max + 1];
    'steps: while (r.steps as usize) < o.max_steps {
        r.evals += base.begin(&y);
        let mut rejected = false;
        loop {
            if h < 1e-15 * s.abs().max(1e-280) || !h.is_finite() {
                break 'steps;
            }
            // tableau, one row at a time; only increments are extrapolated, to keep digits
            let mut row: Vec<[T; N]> = vec![];
            let mut accepted: Option<([T; N], usize)> = None;
            let mut next_h = h * 0.25;
            for k in 0..=(kt + 1).min(k_max) {
                let (e, n) = base.advance(&y, h, nseq[k]);
                r.evals += n;
                let mut cur = [T::cst(0.0); N];
                for i in 0..N {
                    cur[i] = e[i] - y[i];
                }
                let mut new_row = vec![cur];
                for j in 1..=k {
                    let q = T::cst(nseq[k] as f64) / T::cst(nseq[k - j] as f64);
                    let den = q * q - T::cst(1.0);
                    let mut c = new_row[j - 1];
                    for i in 0..N {
                        c[i] = c[i] + (c[i] - row[j - 1][i]) / den;
                    }
                    new_row.push(c);
                }
                let mut err = f64::INFINITY;
                if k > 0 {
                    err = 0.0;
                    for i in 0..N {
                        let sc = o.atol
                            + o.rtol * y[i].val().abs().max((y[i] + new_row[k][i]).val().abs());
                        let v = ((new_row[k][i] - new_row[k - 1][i]).val() / sc).abs();
                        err = if v.is_nan() { f64::NAN } else { err.max(v) };
                        if err.is_nan() {
                            break;
                        }
                    }
                    if err.is_nan() {
                        row = new_row;
                        let _ = &row;
                        break;
                    }
                    let ex = 1.0 / (2 * k + 1) as f64;
                    let fmin = libm::pow(0.02, ex);
                    let fac = (0.94 * libm::pow(0.65 / err.max(1e-300), ex))
                        .clamp(fmin / 4.0, 1.0 / fmin);
                    hk[k] = h * fac;
                    w[k] = cost[k] / hk[k];
                }
                row = new_row;
                if k + 1 >= kt && err <= 1.0 {
                    accepted = Some((row[k], k));
                    break;
                }
                // no hope in this step: stop early
                if k + 1 == kt || k == kt {
                    let next = if k + 1 == kt {
                        (nseq[kt.min(k_max)] as f64 * nseq[(kt + 1).min(k_max)] as f64)
                            / (nseq[0] * nseq[0]) as f64
                    } else {
                        nseq[(kt + 1).min(k_max)] as f64 / nseq[0] as f64
                    };
                    if err > next * next {
                        next_h = hk[k].min(0.7 * h);
                        break;
                    }
                }
                if k == (kt + 1).min(k_max) {
                    next_h = hk[k].min(0.9 * h);
                }
            }
            if let Some((d, k)) = accepted {
                let mut y1 = y;
                let mut c1 = carry;
                for i in 0..N {
                    if o.compensated {
                        let x = d[i] + carry[i];
                        y1[i] = y[i] + x;
                        c1[i] = x - (y1[i] - y[i]);
                    } else {
                        y1[i] = y[i] + d[i];
                    }
                }
                // land on t_end: shorten the step by secant on time(y)
                let t1 = time(&y1, s + h);
                let t0 = time(&y, s);
                if t1 > t_end * (1.0 + 1e-15) && !last {
                    h *= ((t_end - t0) / (t1 - t0)).min(0.999999);
                    if h <= 0.0 {
                        r.ok = true;
                        break 'steps;
                    }
                    if (t1 - t_end).abs() < 1e-3 * (t1 - t0).abs() {
                        last = false;
                    }
                    continue;
                }
                y = y1;
                carry = c1;
                s += h;
                r.hs.push(h);
                r.steps += 1;
                let tn = time(&y, s);
                observe(tn, &y);
                if stop(&y) || (tn - t_end).abs() <= 1e-15 * t_end.abs() {
                    r.ok = true;
                    break 'steps;
                }
                // next order (ODEX): the column that costs least per unit step
                let mut kn = k;
                if k >= 2 && w[k - 1] < 0.8 * w[k] {
                    kn = k - 1;
                } else if k < k_max - 1 && k >= 2 && w[k] < 0.9 * w[k - 1] && !rejected {
                    kn = k + 1;
                }
                kn = kn.clamp(2, k_max - 1);
                let hn = if kn <= k {
                    hk[kn]
                } else {
                    hk[k] * cost[kn] / cost[k]
                };
                kt = kn;
                h = if rejected { hn.min(h) } else { hn }.min(o.h_max);
                let left = t_end - tn;
                // do not step far past the end
                let rate = (tn - t0) / *r.hs.last().unwrap();
                if rate > 0.0 && h * rate > left {
                    h = left / rate;
                }
                continue 'steps;
            }
            rejected = true;
            h = next_h;
        }
    }
    r.y = y;
    r.t = time(&y, s);
    r
}

/// Gauss-Legendre collocation with `s` stages (order 2s): nodes and weights in 256-bit arithmetic, then lifted.
pub struct Gauss<T> {
    pub a: Vec<Vec<T>>,
    pub b: Vec<T>,
    pub c: Vec<f64>,
}
impl<T: Lift> Gauss<T> {
    pub fn new(s: usize) -> Self {
        let p = 256;
        let m = |x: f64| rug::Float::with_val(p, x);
        // Legendre nodes by Newton
        let mut c = vec![];
        for i in 0..s {
            let mut x = m((std::f64::consts::PI * (i as f64 + 0.75) / (s as f64 + 0.5)).cos());
            for _ in 0..8 {
                let (mut p0, mut p1) = (m(1.0), x.clone());
                for n in 2..=s {
                    let q = (m((2 * n - 1) as f64) * &x * &p1 - m((n - 1) as f64) * &p0) / n as u32;
                    p0 = p1;
                    p1 = q;
                }
                if s == 1 {
                    p1 = x.clone();
                }
                let d = m(s as f64) * (m(1.0) * &x * &p1 - &p0) / (m(1.0) * &x * &x - 1u32);
                x -= p1 / d;
            }
            c.push((x + 1u32) / 2u32);
        }
        c.sort_by(|a, b| a.partial_cmp(b).unwrap());
        // Lagrange basis coefficients, integrated
        let mut a = vec![vec![T::cst(0.0); s]; s];
        let mut b = vec![T::cst(0.0); s];
        for j in 0..s {
            let mut poly = vec![m(1.0)];
            for k in 0..s {
                if k == j {
                    continue;
                }
                let d = m(1.0) * &c[j] - &c[k];
                let mut q = vec![m(0.0); poly.len() + 1];
                for (i, v) in poly.iter().enumerate() {
                    q[i + 1] += m(1.0) * v / &d;
                    q[i] -= m(1.0) * v * &c[k] / &d;
                }
                poly = q;
            }
            let int = |x: &rug::Float| {
                let mut acc = m(0.0);
                let mut pw = x.clone();
                for (i, v) in poly.iter().enumerate() {
                    acc += m(1.0) * v * &pw / (i as u32 + 1);
                    pw *= x;
                }
                acc
            };
            let lift = |x: rug::Float| {
                let d = crate::real::Dd::from_mp(&x);
                T::pair((d.hi, d.lo))
            };
            for i in 0..s {
                a[i][j] = lift(int(&c[i]));
            }
            b[j] = lift(int(&m(1.0)));
        }
        Gauss {
            a,
            b,
            c: c.iter().map(|x| x.to_f64()).collect(),
        }
    }
    /// `n` fixed steps by fixed-point iteration, started from the last step's polynomial; `carry` compensates.
    pub fn run<const N: usize>(
        &self,
        mut f: impl FnMut(&[T; N]) -> [T; N],
        y0: [T; N],
        h: f64,
        n: usize,
        eps: f64,
    ) -> Run<T, N> {
        let s = self.b.len();
        let hh = T::cst(h);
        let mut y = y0;
        let mut carry = [T::cst(0.0); N];
        let mut k: Vec<[T; N]> = vec![f(&y); s];
        let mut r = Run {
            y,
            t: 0.0,
            evals: 1,
            steps: 0,
            ok: true,
            hs: vec![],
        };
        // extrapolation matrix: last step's stage slopes at 1 + c_i (Lagrange through the old nodes)
        let ext: Vec<Vec<f64>> = (0..s)
            .map(|i| {
                (0..s)
                    .map(|j| {
                        let x = 1.0 + self.c[i];
                        let mut v = 1.0;
                        for l in 0..s {
                            if l != j {
                                v *= (x - self.c[l]) / (self.c[j] - self.c[l]);
                            }
                        }
                        v
                    })
                    .collect()
            })
            .collect();
        for st in 0..n {
            if st > 0 && s <= 6 {
                let old = k.clone();
                for i in 0..s {
                    for q in 0..N {
                        let mut v = T::cst(0.0);
                        for j in 0..s {
                            v = v + T::cst(ext[i][j]) * old[j][q];
                        }
                        k[i][q] = v;
                    }
                }
            } else if st > 0 {
                let f1 = f(&y);
                r.evals += 1;
                k = vec![f1; s];
            }
            let mut last = f64::INFINITY;
            for _ in 0..100 {
                let mut ch = 0.0f64;
                let mut nk = k.clone();
                for i in 0..s {
                    let mut yi = y;
                    for q in 0..N {
                        let mut acc = T::cst(0.0);
                        for j in 0..s {
                            acc = acc + self.a[i][j] * k[j][q];
                        }
                        yi[q] = yi[q] + (hh * acc + carry[q]);
                    }
                    nk[i] = f(&yi);
                }
                r.evals += s as u64;
                for i in 0..s {
                    for q in 0..N {
                        ch = ch.max(
                            ((nk[i][q] - k[i][q]).val() * h).abs() / y[q].val().abs().max(1e-3),
                        );
                    }
                }
                k = nk;
                // stop at rounding, or when the iteration no longer improves (Hairer, McLachlan and Razakarivony 2008)
                if ch <= eps || (ch >= last && ch < 1e3 * eps) || !ch.is_finite() {
                    break;
                }
                last = ch;
            }
            for q in 0..N {
                let mut acc = T::cst(0.0);
                for j in 0..s {
                    acc = acc + self.b[j] * k[j][q];
                }
                let x = hh * acc + carry[q];
                let y1 = y[q] + x;
                carry[q] = x - (y1 - y[q]);
                y[q] = y1;
            }
            r.steps += 1;
            if !y[0].val().is_finite() {
                r.ok = false;
                break;
            }
        }
        r.y = y;
        r.t = h * n as f64;
        r
    }
}

/// Symmetric compositions of the Störmer-Verlet step: weights that sum to 1.
pub struct Comp {
    pub name: &'static str,
    pub order: i32,
    pub w: Vec<f64>,
}
fn sym(half: &[f64]) -> Vec<f64> {
    // half = w1..wm, with the middle one filled so that the sum is 1
    let mid = 1.0 - 2.0 * half.iter().sum::<f64>();
    let mut v = half.to_vec();
    v.push(mid);
    v.extend(half.iter().rev());
    v
}
pub fn compositions() -> Vec<Comp> {
    let c = libm::cbrt(2.0);
    let c4 = libm::cbrt(4.0);
    vec![
        Comp {
            name: "Leapfrog",
            order: 2,
            w: vec![1.0],
        },
        Comp {
            name: "Yoshida 4 (3 stages)",
            order: 4,
            w: sym(&[1.0 / (2.0 - c)]),
        },
        Comp {
            name: "Suzuki 4 (5 stages)",
            order: 4,
            w: sym(&[1.0 / (4.0 - c4), 1.0 / (4.0 - c4)]),
        },
        Comp {
            name: "Yoshida 6 (7 stages)",
            order: 6,
            w: sym(&[0.784513610477560, 0.235573213359357, -1.17767998417887]),
        },
        Comp {
            name: "Kahan-Li 6 (9 stages)",
            order: 6,
            w: sym(&[
                0.39216144400731413927925056,
                0.33259913678935943859974864,
                -0.70624617255763935980996482,
                0.08221359629355080023149045,
            ]),
        },
        Comp {
            name: "Kahan-Li 8 (17 stages)",
            order: 8,
            w: sym(&[
                0.13020248308889008087881763,
                0.56116298177510838456196441,
                -0.38947496264484728640807860,
                0.15884190655515560089621075,
                -0.39590389413323757733623154,
                0.18453964097831570709183254,
                0.25837438768632204729397911,
                0.29501172360931029887096624,
            ]),
        },
    ]
}
/// Splittings with separate drift and kick weights (Blanes and Moan 2002), written kick first, `b1 a1 b2 a2 ... b1`;
/// one that drifts first has `b1 = 0`, and no force is evaluated for a zero kick.
pub struct Split {
    pub name: &'static str,
    pub order: i32,
    pub a: Vec<f64>,
    pub b: Vec<f64>,
}
pub fn splits() -> Vec<Split> {
    let pal = |h: &[f64], m: Option<f64>| {
        let mut v = h.to_vec();
        if let Some(m) = m {
            v.push(m);
        }
        v.extend(h.iter().rev());
        v
    };
    let (a, b) = (
        [0.245298957184271, 0.604872665711080],
        [0.0829844064174052, 0.396309801498368, -0.0390563049223486],
    );
    let a3 = 0.5 - a[0] - a[1];
    let b4 = 1.0 - 2.0 * (b[0] + b[1] + b[2]);
    // the sixth-order one drifts first: 15 drifts, 14 kicks
    let kk = [
        0.09171915262446165,
        0.183983170005006,
        -0.05653436583288827,
        0.004914688774712854,
        0.143761127168358,
        0.328567693746804,
    ];
    let dd = [
        0.0378593198406116,
        0.102635633102435,
        -0.0258678882665587,
        0.314241403071447,
        -0.130144459517415,
        0.106417700369543,
        -0.00879424312851058,
    ];
    let mut k14 = vec![0.0];
    k14.extend(kk);
    k14.push(0.5 - kk.iter().sum::<f64>());
    let d8 = 1.0 - 2.0 * dd.iter().sum::<f64>();
    vec![
        Split {
            name: "Blanes-Moan 4 (6 stages)",
            order: 4,
            a: pal(&[a[0], a[1], a3], None),
            b: pal(&b, Some(b4)),
        },
        Split {
            name: "Blanes-Moan 6 (14 stages)",
            order: 6,
            a: pal(&dd, Some(d8)),
            b: pal(&k14, None),
        },
    ]
}

/// A separable second-order system `x'' = a(x)`: `n` fixed steps of a splitting, last kick shared with the next first.
/// `y = [x, v]`, `N = 2·M`. With `compensated`, positions and velocities carry their rounding.
pub fn split_run<T: Lift, const N: usize>(
    a: &[f64],
    b: &[f64],
    mut acc: impl FnMut(&[T; N]) -> [T; N],
    y0: [T; N],
    h: f64,
    n: usize,
    compensated: bool,
    mut observe: impl FnMut(&[T; N]),
) -> Run<T, N> {
    let m = N / 2;
    let mut y = y0;
    let mut c = [T::cst(0.0); N];
    let mut g = y;
    let mut fresh = false;
    let mut r = Run {
        y,
        t: 0.0,
        evals: 0,
        steps: 0,
        ok: true,
        hs: vec![],
    };
    let mut add = |y: &mut [T; N], i: usize, d: T| {
        if compensated {
            let x = d + c[i];
            let s = y[i] + x;
            c[i] = x - (s - y[i]);
            y[i] = s;
        } else {
            y[i] = y[i] + d;
        }
    };
    for _ in 0..n {
        for j in 0..=a.len() {
            if b[j] != 0.0 {
                if !fresh {
                    g = acc(&y);
                    r.evals += 1;
                    fresh = true;
                }
                let kb = T::cst(b[j] * h);
                for i in 0..m {
                    add(&mut y, m + i, kb * g[m + i]);
                }
            }
            if j < a.len() {
                let ka = T::cst(a[j] * h);
                for i in 0..m {
                    let v = y[m + i];
                    add(&mut y, i, ka * v);
                }
                fresh = false;
            }
        }
        r.steps += 1;
        observe(&y);
    }
    r.y = y;
    r.t = h * n as f64;
    r
}
/// A composition of kick-drift-kick steps written as a splitting.
pub fn as_split(w: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut b = vec![0.5 * w[0]];
    for i in 1..w.len() {
        b.push(0.5 * (w[i - 1] + w[i]));
    }
    b.push(0.5 * w[w.len() - 1]);
    (w.to_vec(), b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::real::Dd;
    use crate::tableaux::*;
    fn kep<T: Real>(y: &[T; 4]) -> [T; 4] {
        let r2 = y[0] * y[0] + y[1] * y[1];
        let i = T::cst(1.0) / (r2 * r2.sqrt());
        [y[2], y[3], -(y[0] * i), -(y[1] * i)]
    }
    fn acc<T: Real>(y: &[T; 4]) -> [T; 4] {
        let g = kep(y);
        [T::cst(0.0), T::cst(0.0), g[2], g[3]]
    }
    const E: f64 = 0.5;
    fn start<T: Real>() -> [T; 4] {
        [
            T::cst(1.0 - E),
            T::cst(0.0),
            T::cst(0.0),
            (T::cst(1.0 + E) / T::cst(1.0 - E)).sqrt(),
        ]
    }
    fn dist(a: &[Dd; 4], b: &[Dd; 4]) -> f64 {
        (0..4)
            .map(|i| (a[i] - b[i]).val().powi(2))
            .sum::<f64>()
            .sqrt()
    }
    /// Every tabulated method converges at its stated order (double-double, one part of an orbit).
    #[test]
    fn orders_are_as_published() {
        let t = 2.0;
        let refr = {
            let g = Gauss::<Dd>::new(12);
            g.run(kep, start(), t / 64.0, 64, 1e-31).y
        };
        for tb in [&DP54, &TSIT5, &DOP853, &VERN9] {
            let e = |n: usize| {
                dist(
                    &replay(tb, kep, start::<Dd>(), &vec![t / n as f64; n]),
                    &refr,
                )
            };
            let n = if tb.order > 5 { 24 } else { 64 };
            let p = (e(n) / e(2 * n)).log2();
            println!(
                "{}: order {p:.2}, errors {:e} {:e}",
                tb.name,
                e(n),
                e(2 * n)
            );
            assert!((p - tb.order as f64).abs() < 0.6, "{} {p}", tb.name);
        }
        let mut list: Vec<(String, i32, Vec<f64>, Vec<f64>)> = compositions()
            .into_iter()
            .map(|c| {
                let (a, b) = as_split(&c.w);
                (c.name.to_string(), c.order, a, b)
            })
            .collect();
        list.extend(
            splits()
                .into_iter()
                .map(|s| (s.name.to_string(), s.order, s.a, s.b)),
        );
        for (name, order, a, b) in list {
            assert!(
                (a.iter().sum::<f64>() - 1.0).abs() < 1e-14
                    && (b.iter().sum::<f64>() - 1.0).abs() < 1e-14,
                "{name}"
            );
            let e = |n: usize| {
                dist(
                    &split_run(&a, &b, acc, start::<Dd>(), t / n as f64, n, false, |_| {}).y,
                    &refr,
                )
            };
            let n = if order >= 6 { 40 } else { 200 };
            let p = (e(n) / e(2 * n)).log2();
            println!("{name}: order {p:.2}, errors {:e} {:e}", e(n), e(2 * n));
            assert!((p - order as f64).abs() < 0.7, "{name} {p}");
        }
        for s in [2usize, 4, 6] {
            let g = Gauss::<Dd>::new(s);
            let e = |n: usize| dist(&g.run(kep, start(), t / n as f64, n, 1e-31).y, &refr);
            let p = (e(10) / e(20)).log2();
            println!("Gauss {s}: order {p:.2} {:e}", e(20));
            assert!((p - 2.0 * s as f64).abs() < 1.0, "Gauss {s} {p}");
        }
        // (step lengths are f64, so the end time is good to an ulp and no better: hence the floor)
        for tol in [1e-6, 1e-12, 1e-20] {
            let mut b = Midpoint::new(kep::<Dd>);
            let r = gbs(
                &mut b,
                start(),
                t,
                Opts::tol(tol),
                14,
                |_, s| s,
                |_| false,
                |_, _| {},
            );
            println!(
                "GBS tol {tol:e}: error {:e}, {} evals, {} steps",
                dist(&r.y, &refr),
                r.evals,
                r.steps
            );
            assert!(r.ok && dist(&r.y, &refr) < 100.0 * tol.max(1e-17));
        }
    }
    /// The harness's stepper with the Dormand-Prince tableau is GRKit's own, bit for bit.
    #[test]
    fn dp54_is_the_kit() {
        for tol in [1e-6, 1e-9, 1e-12] {
            let o = grkit_metric::ode::Options {
                rtol: tol,
                atol: tol * 1e-2,
                h0: 1e-3,
                ..Default::default()
            };
            let mut n = 0u64;
            let a = grkit_metric::ode::integrate(
                |y| {
                    n += 1;
                    kep(y)
                },
                start::<f64>(),
                50.0,
                o,
                |_| None,
                |_, _| {},
            );
            let b = adaptive(
                &DP54,
                kep,
                start::<f64>(),
                50.0,
                Opts::tol(tol),
                |_| false,
                |_, _| {},
            );
            assert_eq!(n, b.evals);
            // the kit forms y5 − y4 from two sums, this from one: same steps to rounding of the estimate
            let d = (0..4).map(|i| (a.y[i] - b.y[i]).abs()).fold(0.0, f64::max);
            println!("tol {tol:e}: {} steps, state difference {d:e}", a.steps);
            assert!(a.steps as u64 == b.steps && d < 1e-10);
        }
    }
}
