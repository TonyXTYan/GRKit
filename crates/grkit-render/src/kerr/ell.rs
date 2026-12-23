//! Elliptic integrals and Jacobi functions in `f64` for the Kerr renderer.
//!
//! * Carlson `R_F` (real and complex arguments), `R_J` and `R_C` by duplication with Carlson's fifth- and
//!   seventh-order series (Carlson 1995, *Numer. Algorithms* 10, 13–26, Algorithms 1–4; DLMF 19.36.1–2). With
//!   `r = 2⁻⁵³` the stopping rule `4⁻ⁿ Q < |A|` bounds the truncation by about `r` relative.
//! * `K(m) = π/(2 AGM(1, √m'))` and Jacobi `sn`, `cn`, `dn` from the same arithmetic-geometric means, by the descending
//!   Landen transformation in Bulirsch's form (1965, *Numer. Math.* 7, 78) after reducing the argument to `[−K, K]`: one
//!   sine and cosine at the bottom, then only divisions on the way up, no arcsines. `dn` is taken as `√(m' + m cn²)`,
//!   exact algebraically and accurate when `dn` is small.
//! * `F(φ | m)` and `Π(n; w | m)` from them, with every parameter passed with its complement (`m` with
//!   `m' = 1 − m`) so nothing near 1 is formed by subtraction.
//!
//! These are drawing-grade `f64` functions; their accuracy is measured against mpmath (40 digits) and against
//! GRKit's certified Carlson integrals in `grkit-prec` in this crate's tests, not assumed.

use super::cx::C64;
use core::f64::consts::PI;

const R: f64 = 1.1102230246251565e-16; // 2^-53

/// `(3r)^(−1/6)`, the `R_F` stopping constant: `libm::pow(3.0 * R, -1.0 / 6.0)` (checked bit for bit in the
/// tests), held as a constant because `pow` was 7 % of a frame's instructions when evaluated per call.
pub const RF_Q: f64 = f64::from_bits(0x4077bd1fa3849b3c);
/// `(r/4)^(−1/6)`, the `R_J` stopping constant: `libm::pow(0.25 * R, -1.0 / 6.0)` (checked bit for bit).
pub const RJ_Q: f64 = f64::from_bits(0x4081f59ac3c7d6be);
/// `2⁻⁵³`, the unit roundoff the stopping rules are built on.
pub const UNIT_R: f64 = R;

/// Carlson `R_F(x, y, z)`, `x, y, z ≥ 0`, at most one zero.
pub fn rf(x: f64, y: f64, z: f64) -> f64 {
    let (mut x, mut y, mut z) = (x, y, z);
    let a0 = (x + y + z) / 3.0;
    let q = RF_Q * (a0 - x).abs().max((a0 - y).abs()).max((a0 - z).abs());
    let (x0, y0) = (x, y);
    let mut a = a0;
    let mut f = 1.0;
    let mut n = 0;
    while q * f >= a.abs() && n < 60 {
        let (sx, sy, sz) = (x.sqrt(), y.sqrt(), z.sqrt());
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
        a = 0.25 * (a + lam);
        f *= 0.25;
        n += 1;
    }
    let xx = (a0 - x0) * f / a;
    let yy = (a0 - y0) * f / a;
    let zz = -xx - yy;
    let e2 = xx * yy - zz * zz;
    let e3 = xx * yy * zz;
    (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0) / a.sqrt()
}

/// Carlson `R_F` for complex arguments in the plane cut along the negative real axis (DLMF 19.36.1).
pub fn rf_c(x: C64, y: C64, z: C64) -> C64 {
    let (mut x, mut y, mut z) = (x, y, z);
    let a0 = (x + y + z).scale(1.0 / 3.0);
    let q = RF_Q * (a0 - x).abs().max((a0 - y).abs()).max((a0 - z).abs());
    let (x0, y0) = (x, y);
    let mut a = a0;
    let mut f = 1.0;
    let mut n = 0;
    while q * f >= a.abs() && n < 60 {
        let (sx, sy, sz) = (x.sqrt(), y.sqrt(), z.sqrt());
        let lam = sx * sy + sy * sz + sz * sx;
        x = (x + lam).scale(0.25);
        y = (y + lam).scale(0.25);
        z = (z + lam).scale(0.25);
        a = (a + lam).scale(0.25);
        f *= 0.25;
        n += 1;
    }
    let xx = (a0 - x0).scale(f) / a;
    let yy = (a0 - y0).scale(f) / a;
    let zz = -xx - yy;
    let e2 = xx * yy - zz * zz;
    let e3 = xx * yy * zz;
    let one = C64::re(1.0);
    let s = one - e2.scale(0.1) + e3.scale(1.0 / 14.0) + (e2 * e2).scale(1.0 / 24.0)
        - (e2 * e3).scale(3.0 / 44.0);
    s / a.sqrt()
}

/// `R_C(1, 1 + e)`, `e > −1` (DLMF 19.2.17–19 with a series near 0).
pub fn rc1(e: f64) -> f64 {
    if e.abs() < 1e-2 {
        // Σ (−e)^k/(2k+1), tail below |e|^8/17
        let mut s = 0.0;
        let mut t = 1.0;
        for k in 0..8 {
            s += t / (2 * k + 1) as f64;
            t *= -e;
        }
        s
    } else if e > 0.0 {
        let r = e.sqrt();
        libm::atan(r) / r
    } else {
        let r = (-e).sqrt();
        libm::atanh(r) / r
    }
}

/// Carlson `R_J(x, y, z, p)`, `x, y, z ≥ 0` (at most one zero), `p > 0` (Carlson 1995, Algorithm 3).
pub fn rj(x: f64, y: f64, z: f64, p: f64) -> f64 {
    let (mut x, mut y, mut z, mut p) = (x, y, z, p);
    let a0 = (x + y + z + 2.0 * p) / 5.0;
    let delta = (p - x) * (p - y) * (p - z);
    let q = RJ_Q
        * (a0 - x)
            .abs()
            .max((a0 - y).abs())
            .max((a0 - z).abs())
            .max((a0 - p).abs());
    let (x0, y0, z0) = (x, y, z);
    let mut a = a0;
    let mut f = 1.0;
    let mut sum = 0.0;
    let mut n = 0;
    while q * f >= a.abs() && n < 60 {
        let (sx, sy, sz, sp) = (x.sqrt(), y.sqrt(), z.sqrt(), p.sqrt());
        let lam = sx * sy + sy * sz + sz * sx;
        let d = (sp + sx) * (sp + sy) * (sp + sz);
        let e = delta * f * f * f / (d * d);
        sum += f / d * rc1(e);
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
        p = 0.25 * (p + lam);
        a = 0.25 * (a + lam);
        f *= 0.25;
        n += 1;
    }
    let xx = (a0 - x0) * f / a;
    let yy = (a0 - y0) * f / a;
    let zz = (a0 - z0) * f / a;
    let pp = -0.5 * (xx + yy + zz);
    let e2 = xx * yy + xx * zz + yy * zz - 3.0 * pp * pp;
    let e3 = xx * yy * zz + 2.0 * e2 * pp + 4.0 * pp * pp * pp;
    let e4 = (2.0 * xx * yy * zz + e2 * pp + 3.0 * pp * pp * pp) * pp;
    let e5 = xx * yy * zz * pp * pp;
    let s = 1.0 - 3.0 * e2 / 14.0 + e3 / 6.0 + 9.0 * e2 * e2 / 88.0
        - 3.0 * e4 / 22.0
        - 9.0 * e2 * e3 / 52.0
        + 3.0 * e5 / 26.0;
    f * s / (a * a.sqrt()) + 6.0 * sum
}

/// One parameter `m` (with `mc = 1 − m`), `0 ≤ m < 1`: the complete integral and the Landen sequence.
#[derive(Clone, Debug)]
pub struct Jac {
    /// `m`
    pub m: f64,
    /// `1 − m`
    pub mc: f64,
    /// `K(m)`
    pub k: f64,
    /// `(aᵢ, bᵢ)` of the arithmetic-geometric mean, from `(1, √m')`
    land: [(f64, f64); LEVELS],
    /// how many of them
    nl: usize,
    /// the mean itself
    mean: f64,
}

/// Steps of the mean at most. It takes six for `m' = 1e-10` and eight for `m' = 1e-300`.
const LEVELS: usize = 12;

impl Jac {
    /// The parameter `m` with its complement `mc` (pass both exactly; `m + mc = 1` to rounding).
    pub fn new(m: f64, mc: f64) -> Self {
        let mut land = [(0.0, 0.0); LEVELS];
        let (mut a, mut b) = (1.0, mc.sqrt());
        let mut nl = 0;
        loop {
            land[nl] = (a, b);
            nl += 1;
            let next = 0.5 * (a + b);
            // the next gap is the square of this one over 8a, so from here it is below rounding
            if (a - b).abs() <= 1e-8 * a || nl == LEVELS {
                a = next;
                break;
            }
            b = (a * b).sqrt();
            a = next;
        }
        Jac {
            m,
            mc,
            k: PI / (2.0 * a),
            land,
            nl,
            mean: a,
        }
    }

    /// `(sn, cn, dn)` for `|u| ≤ K` (no reduction).
    fn sncndn_red(&self, u: f64) -> (f64, f64, f64) {
        let v = self.mean * u;
        let (s, c) = (libm::sin(v), libm::cos(v));
        if s == 0.0 {
            return (s, c, 1.0);
        }
        // `t` is cs = cn/sn times the level's mean
        let mut x = c / s;
        let mut t = self.mean * x;
        let mut d = 1.0;
        for &(a, b) in self.land[..self.nl].iter().rev() {
            x *= t;
            t *= d;
            d = (b + x) / (a + x);
            x = t / a;
        }
        let sn = libm::copysign(1.0 / (t * t + 1.0).sqrt(), s);
        let cn = t * sn;
        (sn, cn, (self.mc + self.m * cn * cn).sqrt())
    }

    /// Split `u = 2Kj + u'`, `|u'| ≤ K`.
    pub fn reduce(&self, u: f64) -> (f64, f64) {
        let j = libm::round(u / (2.0 * self.k));
        (j, u - 2.0 * self.k * j)
    }

    /// `(sn, cn, dn)(u | m)` for any `u`.
    pub fn sncndn(&self, u: f64) -> (f64, f64, f64) {
        let (j, ur) = self.reduce(u);
        let (s, c, d) = self.sncndn_red(ur);
        if (j as i64) % 2 == 0 {
            (s, c, d)
        } else {
            (-s, -c, d)
        }
    }

    /// `F(φ | m)` for any real amplitude `φ` (`F(φ + π) = F(φ) + 2K`).
    pub fn f(&self, phi: f64) -> f64 {
        let j = libm::round(phi / PI);
        let p = phi - PI * j;
        let (s, c) = (libm::sin(p), libm::cos(p));
        2.0 * self.k * j + s * rf(c * c, c * c + self.mc * s * s, 1.0)
    }

    /// Complete `Π(n | m)` for `0 ≤ n < 1`, with `nc = 1 − n` passed exactly. Every term is positive, so there
    /// is no cancellation even as `n → 1` (where `Π ~ π/(2√(nc(1 − m/n)))`).
    pub fn pi_c(&self, n: f64, nc: f64) -> f64 {
        self.k + n / 3.0 * rj(0.0, self.mc, 1.0, nc)
    }

    /// `∫₀^w dw' / (1 − n sn²(w' | m))` for any `w`, `0 ≤ n < 1` (`nc = 1 − n`, `pic = Π(n | m)`): whole
    /// half-periods by `pic`, the rest by `w' + (n/3) sn³ R_J(cn², dn², 1, nc + n cn²)` (DLMF 19.25.14 with
    /// `F(am w') = w'`). All terms carry the sign of `w'`, so nothing cancels.
    pub fn pi_w(&self, n: f64, nc: f64, w: f64, pic: f64) -> f64 {
        let (j, wr) = self.reduce(w);
        let (s, c, d) = self.sncndn_red(wr);
        2.0 * j * pic + wr + n / 3.0 * s * s * s * rj(c * c, d * d, 1.0, nc + n * c * c)
    }
}
