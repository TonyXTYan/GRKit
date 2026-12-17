//! Roots of the Kerr radial potential `R(r) = r⁴ + A r² + B r + C` (depressed quartic; `A = a² − η − λ²`,
//! `B = 2(η + (λ − a)²)`, `C = −a²η`, Boyer–Lindquist `r`, `M = 1`).
//!
//! Ferrari's method: the resolvent cubic `y³ − A y² − 4C y + (4AC − B²) = 0` has a real root `y ≥ A`; with
//! `s = √(y − A)` the quartic factors as `(r² − s r + y/2 + B/(2s)) (r² + s r + y/2 − B/(2s))`. Each quadratic is
//! solved without cancellation and every root is then polished by Newton's method on the quartic itself (real
//! roots in `f64`, complex ones in complex arithmetic), accepting a step only when it lowers `|R|`.

use super::cx::C64;

/// The four roots, real ones sorted ascending.
#[derive(Clone, Copy, Debug)]
pub enum Roots {
    /// four real roots `r1 ≤ r2 ≤ r3 ≤ r4`
    Four([f64; 4]),
    /// two real roots `r1 ≤ r2` and the complex pair `z, z̄` (`Im z > 0`)
    Two([f64; 2], C64),
    /// two complex pairs (`Im > 0`), the first with the smaller real part
    None(C64, C64),
}

fn quartic(a: f64, b: f64, c: f64, r: f64) -> (f64, f64) {
    let r2 = r * r;
    ((r2 + a) * r2 + b * r + c, (4.0 * r2 + 2.0 * a) * r + b)
}

fn quartic_c(a: f64, b: f64, c: f64, z: C64) -> (C64, C64) {
    let z2 = z * z;
    let f = (z2 + C64::re(a)) * z2 + z.scale(b) + C64::re(c);
    let d = (z2.scale(4.0) + C64::re(2.0 * a)) * z + C64::re(b);
    (f, d)
}

fn polish(a: f64, b: f64, c: f64, mut r: f64) -> f64 {
    let (mut f, _) = quartic(a, b, c, r);
    for _ in 0..4 {
        let (_, d) = quartic(a, b, c, r);
        if d == 0.0 || f == 0.0 {
            break;
        }
        let rn = r - f / d;
        let (fnew, _) = quartic(a, b, c, rn);
        if fnew.abs() < f.abs() {
            r = rn;
            f = fnew;
        } else {
            break;
        }
    }
    r
}

fn polish_c(a: f64, b: f64, c: f64, mut z: C64) -> C64 {
    let (mut f, _) = quartic_c(a, b, c, z);
    for _ in 0..4 {
        let (_, d) = quartic_c(a, b, c, z);
        if d.abs() == 0.0 || f.abs() == 0.0 {
            break;
        }
        let zn = z - f / d;
        let (fnew, _) = quartic_c(a, b, c, zn);
        if fnew.abs() < f.abs() {
            z = zn;
            f = fnew;
        } else {
            break;
        }
    }
    z
}

/// Roots of `x² + p x + q` without cancellation: `Ok([lo, hi])` if real, `Err(z)` with `Im z > 0` otherwise.
fn quad(p: f64, q: f64) -> Result<[f64; 2], C64> {
    let disc = 0.25 * p * p - q;
    if disc >= 0.0 {
        let t = -0.5 * p - libm::copysign(disc.sqrt(), p);
        let (x1, x2) = if t == 0.0 { (0.0, 0.0) } else { (t, q / t) };
        Ok(if x1 <= x2 { [x1, x2] } else { [x2, x1] })
    } else {
        Err(C64::new(-0.5 * p, (-disc).sqrt()))
    }
}

/// Largest real root of the resolvent cubic `y³ − A y² − 4C y + (4AC − B²)`, at least `A`.
fn resolvent(a: f64, b: f64, c: f64) -> f64 {
    let (b2, c2, d2) = (-a, -4.0 * c, 4.0 * a * c - b * b);
    let p = c2 - b2 * b2 / 3.0;
    let q = 2.0 * b2 * b2 * b2 / 27.0 - b2 * c2 / 3.0 + d2;
    let disc = 0.25 * q * q + p * p * p / 27.0;
    let t = if disc > 0.0 {
        let u = libm::cbrt(-0.5 * q - libm::copysign(disc.sqrt(), q));
        if u == 0.0 {
            0.0
        } else {
            u - p / (3.0 * u)
        }
    } else if p < 0.0 {
        let rr = (-p / 3.0).sqrt();
        let arg = (-0.5 * q / (rr * rr * rr)).clamp(-1.0, 1.0);
        2.0 * rr * libm::cos(libm::acos(arg) / 3.0)
    } else {
        0.0
    };
    let mut y = (t - b2 / 3.0).max(a);
    // Newton polish on the cubic, kept at or above A.
    for _ in 0..3 {
        let f = ((y + b2) * y + c2) * y + d2;
        let d = (3.0 * y + 2.0 * b2) * y + c2;
        if d <= 0.0 || f == 0.0 {
            break;
        }
        y = (y - f / d).max(a);
    }
    y
}

/// The roots of `r⁴ + A r² + B r + C`.
pub fn roots(a: f64, b: f64, c: f64) -> Roots {
    let scale = 1.0 + a.abs().max(b.abs().sqrt()).max(c.abs().sqrt());
    let (q1, q2) = if b.abs() <= 1e-14 * scale * scale * scale.sqrt() {
        // biquadratic: x² + A x + C with x = r²
        match quad(a, c) {
            Ok([x1, x2]) => {
                let f = |x: f64| -> Result<[f64; 2], C64> {
                    if x >= 0.0 {
                        let s = x.sqrt();
                        Ok([-s, s])
                    } else {
                        Err(C64::new(0.0, (-x).sqrt()))
                    }
                };
                (f(x1), f(x2))
            }
            Err(z) => {
                let w = z.sqrt();
                (Err(C64::new(-w.re, w.im)), Err(w))
            }
        }
    } else {
        let y = resolvent(a, b, c);
        let s = (y - a).max(0.0).sqrt();
        if s == 0.0 {
            return roots(a, 0.0, c);
        }
        (
            quad(-s, 0.5 * y + b / (2.0 * s)),
            quad(s, 0.5 * y - b / (2.0 * s)),
        )
    };
    let mut re = Vec::with_capacity(4);
    let mut cx = Vec::with_capacity(2);
    for q in [q1, q2] {
        match q {
            Ok(r) => {
                re.push(polish(a, b, c, r[0]));
                re.push(polish(a, b, c, r[1]));
            }
            Err(z) => {
                let z = polish_c(a, b, c, z);
                cx.push(C64::new(z.re, z.im.abs()));
            }
        }
    }
    re.sort_by(|x, y| x.total_cmp(y));
    cx.sort_by(|x, y| x.re.total_cmp(&y.re));
    match (re.len(), cx.len()) {
        (4, _) => Roots::Four([re[0], re[1], re[2], re[3]]),
        (2, _) => Roots::Two([re[0], re[1]], cx[0]),
        _ => Roots::None(cx[0], cx[1]),
    }
}
