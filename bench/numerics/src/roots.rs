//! Root-finders on a bracket. All take `f` returning `(value, slope)` for an increasing function with
//! `f(lo) <= 0 <= f(hi)`, and stop at SRKit's own tolerance, so the counts compare like with like. Methods that use
//! no slope ignore it.

pub const TOL: f64 = 4e-16;

fn floor_of(lo: f64, hi: f64) -> f64 {
    let s = lo.abs().max(hi.abs());
    if s.is_finite() {
        s.min(1.0)
    } else {
        1.0
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Method {
    /// SRKit main: Newton kept in the bracket, up to 100 steps, then whatever `t` is.
    KitMain,
    /// The repair of 23 Dec 2026: the same, then bisection of what is left.
    KitRepaired,
    /// The repair, with the stopping test on Newton's own step moved ahead of the bracket test. In the kit a step
    /// that rounds to nothing (`next == t == a`) counts as leaving the bracket, and sends a converged search back to
    /// the middle of it.
    NewtonEarly,
    /// Newton with Numerical Recipes' rule (a step must halve the one before, else bisect), as srkit-gravity's Kepler step.
    Rtsafe,
    /// Newton with the step held to ITP's minmax interval: never more than `SLACK` evaluations past bisection.
    NewtonMinmax,
    Brent,
    Chandrupatla,
    Itp,
    Toms748,
    Ridders,
    Bisect,
}
impl Method {
    pub const ALL: [Method; 11] = [
        Method::KitMain,
        Method::KitRepaired,
        Method::NewtonEarly,
        Method::Rtsafe,
        Method::NewtonMinmax,
        Method::Brent,
        Method::Chandrupatla,
        Method::Itp,
        Method::Toms748,
        Method::Ridders,
        Method::Bisect,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Method::KitMain => "Newton in a bracket (SRKit main)",
            Method::KitRepaired => "Newton in a bracket, then bisection (repaired)",
            Method::NewtonEarly => "Newton in a bracket, step tested first",
            Method::Rtsafe => "Newton, step must halve (rtsafe)",
            Method::NewtonMinmax => "Newton held to the minmax interval",
            Method::Brent => "Brent",
            Method::Chandrupatla => "Chandrupatla",
            Method::Itp => "ITP",
            Method::Toms748 => "TOMS 748",
            Method::Ridders => "Ridders",
            Method::Bisect => "Bisection",
        }
    }
    pub fn uses_slope(self) -> bool {
        matches!(
            self,
            Method::KitMain
                | Method::KitRepaired
                | Method::NewtonEarly
                | Method::Rtsafe
                | Method::NewtonMinmax
        )
    }
}

/// Free Newton steps before the minmax interval starts to bite.
pub const SLACK: i32 = 8;

pub fn solve<F: FnMut(f64) -> (f64, f64)>(
    m: Method,
    mut f: F,
    lo: f64,
    hi: f64,
    guess: f64,
) -> f64 {
    match m {
        Method::KitMain => newton_kit(f, lo, hi, guess, false),
        Method::KitRepaired => newton_kit(f, lo, hi, guess, true),
        Method::NewtonEarly => newton_early(f, lo, hi, guess),
        Method::Rtsafe => rtsafe(f, lo, hi, guess),
        Method::NewtonMinmax => newton_minmax(f, lo, hi, guess),
        Method::Brent => brent(|x| f(x).0, lo, hi),
        Method::Chandrupatla => chandrupatla(|x| f(x).0, lo, hi),
        Method::Itp => itp(|x| f(x).0, lo, hi),
        Method::Toms748 => toms748(|x| f(x).0, lo, hi),
        Method::Ridders => ridders(|x| f(x).0, lo, hi),
        Method::Bisect => bisect(|x| f(x).0, lo, hi),
    }
}

/// A copy of `srkit_core::roots::newton`, before and after the repair (tested bit for bit against both).
pub fn newton_kit<F: FnMut(f64) -> (f64, f64)>(
    mut f: F,
    lo: f64,
    hi: f64,
    guess: f64,
    repaired: bool,
) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let floor = floor_of(lo, hi);
    let mut t = guess.max(a).min(b);
    for _ in 0..100 {
        let (value, slope) = f(t);
        if value > 0.0 {
            b = t;
        } else {
            a = t;
        }
        if value == 0.0 {
            return t;
        }
        let mut next = t - value / slope;
        if !(next > a && next < b) {
            next = 0.5 * (a + b);
        }
        let scale = t.abs().max(floor);
        if (next - t).abs() <= TOL * scale || b - a <= 2.0 * TOL * scale {
            return next;
        }
        t = next;
    }
    if !repaired {
        return t;
    }
    loop {
        let mid = 0.5 * (a + b);
        let scale = mid.abs().max(floor);
        if !(mid > a && mid < b) || b - a <= 2.0 * TOL * scale {
            return mid;
        }
        if f(mid).0 > 0.0 {
            b = mid;
        } else {
            a = mid;
        }
    }
}

pub fn newton_early<F: FnMut(f64) -> (f64, f64)>(mut f: F, lo: f64, hi: f64, guess: f64) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let floor = floor_of(lo, hi);
    let mut t = guess.max(a).min(b);
    for _ in 0..100 {
        let (value, slope) = f(t);
        if value > 0.0 {
            b = t;
        } else {
            a = t;
        }
        let mut next = t - value / slope;
        let scale = t.abs().max(floor);
        if value == 0.0 || (next - t).abs() <= TOL * scale {
            return next.max(lo).min(hi);
        }
        if !(next > a && next < b) {
            next = 0.5 * (a + b);
        }
        if b - a <= 2.0 * TOL * scale {
            return next;
        }
        t = next;
    }
    bisect(|x| f(x).0, a, b)
}

pub fn rtsafe<F: FnMut(f64) -> (f64, f64)>(mut f: F, lo: f64, hi: f64, guess: f64) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let floor = floor_of(lo, hi);
    let mut t = guess.max(a).min(b);
    let mut last = b - a;
    for _ in 0..400 {
        let (v, d) = f(t);
        if v > 0.0 {
            b = t;
        } else {
            a = t;
        }
        if v == 0.0 {
            return t;
        }
        let mut next = t - v / d;
        if !(next > a && next < b && (2.0 * v).abs() <= (last * d).abs()) {
            next = 0.5 * (a + b);
        }
        last = next - t;
        let scale = t.abs().max(floor);
        if last.abs() <= TOL * scale || b - a <= 2.0 * TOL * scale {
            return next;
        }
        t = next;
    }
    t
}

pub fn newton_minmax<F: FnMut(f64) -> (f64, f64)>(mut f: F, lo: f64, hi: f64, guess: f64) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let floor = floor_of(lo, hi);
    let eps = TOL * lo.abs().min(hi.abs()).max(floor);
    let mut t = guess.max(a).min(b);
    // eps · 2^nmax is the budget: at step j the bracket is at most eps · 2^(nmax − j + 1)
    let nmax = libm::ceil(libm::log2((b - a) / (2.0 * eps))).max(0.0) as i32 + SLACK;
    let mut budget = libm::ldexp(eps, nmax);
    loop {
        let (v, d) = f(t);
        if v > 0.0 {
            b = t;
        } else {
            a = t;
        }
        if v == 0.0 {
            return t;
        }
        budget *= 0.5;
        let mid = 0.5 * (a + b);
        let mut next = t - v / d;
        let scale = t.abs().max(floor);
        if (next - t).abs() <= TOL * scale {
            return next.max(lo).min(hi);
        }
        if !(next > a && next < b) {
            next = mid;
        }
        if (next - t).abs() <= TOL * scale || b - a <= 2.0 * TOL * scale {
            return next;
        }
        let r = budget - 0.5 * (b - a);
        if (next - mid).abs() > r {
            next = if r > 0.0 {
                mid + r.copysign(next - mid)
            } else {
                mid
            };
        }
        if !(next > a && next < b) {
            return mid;
        }
        t = next;
    }
}

pub fn bisect<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let floor = floor_of(lo, hi);
    loop {
        let m = 0.5 * (a + b);
        if b - a <= 2.0 * TOL * m.abs().max(floor) || !(m > a && m < b) {
            return m;
        }
        if f(m) > 0.0 {
            b = m;
        } else {
            a = m;
        }
    }
}

/// Brent 1973 (`zeroin`).
pub fn brent<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let floor = floor_of(lo, hi);
    let (mut a, mut b) = (lo, hi);
    let (mut fa, mut fb) = (f(a), f(b));
    if fa == 0.0 {
        return a;
    }
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for _ in 0..3000 {
        if (fb > 0.0) == (fc > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol = TOL * b.abs().max(floor);
        let m = 0.5 * (c - b);
        if m.abs() <= tol || fb == 0.0 {
            return b;
        }
        if e.abs() < tol || fa.abs() <= fb.abs() {
            d = m;
            e = m;
        } else {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * m * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (tol * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol { d } else { tol.copysign(m) };
        fb = f(b);
    }
    b
}

/// Chandrupatla 1997: inverse quadratic interpolation where it is provably monotone, else bisection.
pub fn chandrupatla<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let floor = floor_of(lo, hi);
    let (mut a, mut b) = (hi, lo);
    let (mut fa, mut fb) = (f(a), f(b));
    let (mut c, mut fc);
    let mut t = 0.5;
    for _ in 0..3000 {
        let x = a + t * (b - a);
        let fx = f(x);
        if (fx > 0.0) == (fa > 0.0) {
            c = a;
            fc = fa;
        } else {
            c = b;
            b = a;
            fc = fb;
            fb = fa;
        }
        a = x;
        fa = fx;
        let (xm, fm) = if fa.abs() < fb.abs() {
            (a, fa)
        } else {
            (b, fb)
        };
        let tol = TOL * xm.abs().max(floor);
        let tl = tol / (b - a).abs();
        if tl > 0.5 || fm == 0.0 {
            return xm;
        }
        let xi = (a - b) / (c - b);
        let phi = (fa - fb) / (fc - fb);
        t = if phi * phi < xi && (1.0 - phi) * (1.0 - phi) < 1.0 - xi {
            fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
        } else {
            0.5
        };
        t = t.max(tl).min(1.0 - tl);
    }
    a
}

/// Oliveira and Takahashi 2020, with k1 = 0.2/(b−a), k2 = 2, n0 = 1.
pub fn itp<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let floor = floor_of(lo, hi);
    let (mut a, mut b) = (lo, hi);
    let (mut fa, mut fb) = (f(a), f(b));
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    let w0 = b - a;
    let k1 = 0.2 / w0;
    // the tolerance is fixed up front (the method needs it for its budget): that of the smaller end
    let eps = TOL * a.abs().min(b.abs()).max(floor);
    let nmax = libm::ceil(libm::log2(w0 / (2.0 * eps))).max(0.0) as i32 + 1;
    let mut budget = libm::ldexp(eps, nmax);
    for _ in 0..3000 {
        let mid = 0.5 * (a + b);
        if b - a <= 2.0 * TOL * mid.abs().max(floor) || !(mid > a && mid < b) {
            return mid;
        }
        let r = budget - 0.5 * (b - a);
        let xf = (fb * a - fa * b) / (fb - fa);
        let sigma = (mid - xf).signum();
        let delta = k1 * (b - a) * (b - a);
        let xt = if delta <= (mid - xf).abs() {
            xf + sigma * delta
        } else {
            mid
        };
        let mut x = if (xt - mid).abs() <= r {
            xt
        } else {
            mid - sigma * r
        };
        if !(x > a && x < b) {
            x = mid;
        }
        let y = f(x);
        if y > 0.0 {
            b = x;
            fb = y;
        } else if y < 0.0 {
            a = x;
            fa = y;
        } else {
            return x;
        }
        budget *= 0.5;
    }
    0.5 * (a + b)
}

pub fn ridders<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let floor = floor_of(lo, hi);
    let (mut a, mut b) = (lo, hi);
    let (mut fa, mut fb) = (f(a), f(b));
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    let mut last = f64::NAN;
    for _ in 0..3000 {
        let m = 0.5 * (a + b);
        let scale = m.abs().max(floor);
        if b - a <= 2.0 * TOL * scale || !(m > a && m < b) {
            return m;
        }
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        let s = libm::sqrt(fm * fm - fa * fb);
        let x = m - (m - a) * fm / s; // increasing f: sign(fa − fb) = −1
        if (x - last).abs() <= TOL * scale {
            return x;
        }
        last = x;
        let fx = f(x);
        if fx == 0.0 {
            return x;
        }
        if fm < 0.0 {
            a = m;
            fa = fm;
        } else {
            b = m;
            fb = fm;
        }
        if x > a && x < b {
            if fx < 0.0 {
                a = x;
                fa = fx;
            } else {
                b = x;
                fb = fx;
            }
        }
    }
    0.5 * (a + b)
}

/// Alefeld, Potra and Shi 1995, algorithm 4.2 (as in Boost's `toms748_solve`).
pub fn toms748<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    let floor = floor_of(lo, hi);
    let (mut a, mut b) = (lo, hi);
    let (mut fa, mut fb) = (f(a), f(b));
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    let done = |a: f64, b: f64| {
        b - a <= 2.0 * TOL * (0.5 * (a + b)).abs().max(floor)
            || !(0.5 * (a + b) > a && 0.5 * (a + b) < b)
    };
    let (mut d, mut fd, mut e, mut fe) = (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    // one bracketing step at c
    macro_rules! bracket {
        ($c:expr) => {{
            let mut c = $c;
            let tol = 2.0 * f64::EPSILON;
            if (b - a) < 2.0 * tol * a.abs() {
                c = 0.5 * (a + b);
            } else if c <= a + a.abs() * tol {
                c = a + a.abs().max(floor) * tol;
            } else if c >= b - b.abs() * tol {
                c = b - b.abs().max(floor) * tol;
            }
            if !(c > a && c < b) {
                c = 0.5 * (a + b);
            }
            let fc = f(c);
            if fc == 0.0 {
                return c;
            }
            if (fa < 0.0) != (fc < 0.0) {
                d = b;
                fd = fb;
                b = c;
                fb = fc;
            } else {
                d = a;
                fd = fa;
                a = c;
                fa = fc;
            }
        }};
    }
    let secant = |a: f64, b: f64, fa: f64, fb: f64| {
        let c = a - fa / (fb - fa) * (b - a);
        let tol = 5.0 * f64::EPSILON;
        if c <= a + a.abs() * tol || c >= b - b.abs() * tol {
            0.5 * (a + b)
        } else {
            c
        }
    };
    let quad = |a: f64, b: f64, d: f64, fa: f64, fb: f64, fd: f64, n: u32| {
        let bb = (fb - fa) / (b - a);
        let aa = ((fd - fb) / (d - b) - bb) / (d - a);
        if aa == 0.0 || !aa.is_finite() {
            return secant(a, b, fa, fb);
        }
        let mut c = if (aa > 0.0) == (fa > 0.0) { a } else { b };
        for _ in 0..n {
            let num = fa + (bb + aa * (c - b)) * (c - a);
            let den = bb + aa * (2.0 * c - a - b);
            c -= num / den;
        }
        if c <= a || c >= b || !c.is_finite() {
            secant(a, b, fa, fb)
        } else {
            c
        }
    };
    let cubic = |a: f64, b: f64, d: f64, e: f64, fa: f64, fb: f64, fd: f64, fe: f64| {
        let q11 = (d - e) * fd / (fe - fd);
        let q21 = (b - d) * fb / (fd - fb);
        let q31 = (a - b) * fa / (fb - fa);
        let d21 = (b - d) * fd / (fd - fb);
        let d31 = (a - b) * fb / (fb - fa);
        let q22 = (d21 - q11) * fb / (fe - fb);
        let q32 = (d31 - q21) * fa / (fd - fa);
        let d32 = (d31 - q21) * fd / (fd - fa);
        let q33 = (d32 - q22) * fa / (fe - fa);
        let c = a + q31 + q32 + q33;
        if c <= a || c >= b || !c.is_finite() {
            f64::NAN
        } else {
            c
        }
    };
    if !done(a, b) {
        bracket!(secant(a, b, fa, fb));
        if !done(a, b) {
            let c = quad(a, b, d, fa, fb, fd, 2);
            e = d;
            fe = fd;
            bracket!(c);
        }
    }
    for _ in 0..1000 {
        if done(a, b) {
            break;
        }
        let w0 = b - a;
        for n in [2u32, 3] {
            let distinct = {
                let m = 32.0 * f64::MIN_POSITIVE;
                (fa - fb).abs() > m
                    && (fa - fd).abs() > m
                    && (fa - fe).abs() > m
                    && (fb - fd).abs() > m
                    && (fb - fe).abs() > m
                    && (fd - fe).abs() > m
            };
            let mut c = if distinct {
                cubic(a, b, d, e, fa, fb, fd, fe)
            } else {
                f64::NAN
            };
            if c.is_nan() {
                c = quad(a, b, d, fa, fb, fd, n);
            }
            e = d;
            fe = fd;
            bracket!(c);
            if done(a, b) {
                return 0.5 * (a + b);
            }
        }
        let (u, fu) = if fa.abs() < fb.abs() {
            (a, fa)
        } else {
            (b, fb)
        };
        let mut c = u - 2.0 * (fu / (fb - fa)) * (b - a);
        if (c - u).abs() > 0.5 * (b - a) {
            c = 0.5 * (a + b);
        }
        e = d;
        fe = fd;
        bracket!(c);
        if done(a, b) {
            break;
        }
        if b - a >= 0.5 * w0 {
            e = d;
            fe = fd;
            bracket!(0.5 * (a + b));
        }
    }
    0.5 * (a + b)
}

#[cfg(test)]
mod tests {
    use super::*;
    /// The harness's copies are SRKit's own code, before and after the repair.
    #[test]
    fn copies_match_the_kit_bit_for_bit() {
        let mut g = crate::util::Rng::new(1);
        for _ in 0..200_000 {
            let e = 1.0 - g.lg(-9.0, -0.01);
            let m = g.r(0.0, 3.0);
            let f = |x: f64| (x - e * libm::sin(x) - m, 1.0 - e * libm::cos(x));
            let gs = g.r(m - e, m + e);
            let a = newton_kit(f, m - e, m + e, gs, false);
            assert_eq!(
                a.to_bits(),
                srkit_core::roots::newton(f, m - e, m + e, gs).to_bits()
            );
            let b = newton_kit(f, m - e, m + e, gs, true);
            assert_eq!(
                b.to_bits(),
                srkit_core_roots::roots::newton(f, m - e, m + e, gs).to_bits()
            );
        }
    }
    #[test]
    fn all_find_simple_roots() {
        for m in Method::ALL {
            for (lo, hi) in [(0.0, 3.0), (1.0, 100.0)] {
                let mut n = 0;
                let r = solve(
                    m,
                    |x| {
                        n += 1;
                        (x * x * x - 5.0, 3.0 * x * x)
                    },
                    lo,
                    hi,
                    2.0,
                );
                assert!((r - 5f64.cbrt()).abs() < 2e-15, "{m:?} {r} {n}");
            }
        }
    }
}
