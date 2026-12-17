//! Truncated Taylor series in one variable with interval coefficients: automatic differentiation that also
//! bounds derivatives over a whole interval.
//!
//! Coefficient `k` is `f⁽ᵏ⁾/k!`. Seeding the variable with a point gives the series at that point (enclosed);
//! seeding it with an interval `X` gives coefficients that enclose `f⁽ᵏ⁾(ξ)/k!` for every `ξ ∈ X`, which is
//! what bounds a Lagrange remainder.

use crate::interval::Interval;

/// Number of coefficients: the series runs to order `ORDER`, `x⁰ … x^ORDER`.
pub const LEN: usize = 9;
/// The highest order kept; even, so that `x^ORDER ≥ 0` in the remainder.
pub const ORDER: usize = LEN - 1;

#[derive(Clone, Copy, Debug)]
pub struct Tay(pub [Interval; LEN]);

impl Tay {
    /// A constant.
    pub fn constant(c: Interval) -> Tay {
        let mut a = [Interval::ZERO; LEN];
        a[0] = c;
        Tay(a)
    }

    /// The independent variable at `x` (a point or an interval).
    pub fn var(x: Interval) -> Tay {
        let mut a = [Interval::ZERO; LEN];
        a[0] = x;
        a[1] = Interval::point(1.0);
        Tay(a)
    }

    /// Scale by a constant interval.
    pub fn scale(self, c: Interval) -> Tay {
        let mut a = self.0;
        for x in a.iter_mut() {
            *x = *x * c;
        }
        Tay(a)
    }

    /// Add a constant.
    pub fn shift(self, c: Interval) -> Tay {
        let mut a = self.0;
        a[0] = a[0] + c;
        Tay(a)
    }

    pub fn sqrt(self) -> Tay {
        let a = self.0;
        let mut y = [Interval::ZERO; LEN];
        y[0] = a[0].sqrt();
        let two_y0 = y[0] + y[0];
        for k in 1..LEN {
            let mut s = a[k];
            for i in 1..k {
                s = s - y[i] * y[k - i];
            }
            y[k] = s / two_y0;
        }
        Tay(y)
    }
}

impl core::ops::Add for Tay {
    type Output = Tay;
    fn add(self, o: Tay) -> Tay {
        let mut a = self.0;
        for (x, y) in a.iter_mut().zip(o.0) {
            *x = *x + y;
        }
        Tay(a)
    }
}

impl core::ops::Sub for Tay {
    type Output = Tay;
    fn sub(self, o: Tay) -> Tay {
        let mut a = self.0;
        for (x, y) in a.iter_mut().zip(o.0) {
            *x = *x - y;
        }
        Tay(a)
    }
}

impl core::ops::Mul for Tay {
    type Output = Tay;
    fn mul(self, o: Tay) -> Tay {
        let (a, b) = (self.0, o.0);
        let mut c = [Interval::ZERO; LEN];
        for k in 0..LEN {
            let mut s = a[0] * b[k];
            for i in 1..=k {
                s = s + a[i] * b[k - i];
            }
            c[k] = s;
        }
        Tay(c)
    }
}

impl core::ops::Div for Tay {
    type Output = Tay;
    fn div(self, o: Tay) -> Tay {
        let (a, b) = (self.0, o.0);
        let mut q = [Interval::ZERO; LEN];
        for k in 0..LEN {
            let mut s = a[k];
            for i in 1..=k {
                s = s - b[i] * q[k - i];
            }
            q[k] = s / b[0];
        }
        Tay(q)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn series_of_one_over_root() {
        // f(x) = 1/√(1 + x) at 0: coefficients binom(−1/2, k).
        let x = Tay::var(Interval::point(0.0));
        let f = Tay::constant(Interval::point(1.0)) / x.shift(Interval::point(1.0)).sqrt();
        let mut c = 1.0;
        for k in 0..LEN {
            assert!(
                f.0[k].contains(c) || (f.0[k].mid() - c).abs() < 1e-15,
                "{k}"
            );
            c *= (-0.5 - k as f64) / (k as f64 + 1.0);
        }
    }

    #[test]
    fn coefficients_over_an_interval_enclose_pointwise_ones() {
        // f(x) = x³ / (2 + x): coefficients over [0.1, 0.3] hold those at 0.2.
        let f = |x: Tay| x * x * x / x.shift(Interval::point(2.0));
        let over = f(Tay::var(Interval::new(0.1, 0.3)));
        let at = f(Tay::var(Interval::point(0.2)));
        for k in 0..LEN {
            assert!(
                over.0[k].lo() <= at.0[k].lo() && at.0[k].hi() <= over.0[k].hi(),
                "{k}"
            );
        }
    }
}
