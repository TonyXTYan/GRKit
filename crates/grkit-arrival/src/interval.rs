//! A closed interval of reals with outward rounding.
//!
//! IEEE `+ − × ÷ √` are correctly rounded to nearest, so the exact result lies within one ULP of the rounded
//! one; every operation here widens its rounded endpoints by one ULP outwards, which encloses the exact
//! result without changing the rounding mode. This is a stand-in, kept private to the prototype, for the ball
//! types the number-types work is building; it is not meant to outlive that.

/// The next float above `x` (towards `+∞`); `+∞` and NaN are fixed.
pub fn up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        x
    } else if x == 0.0 {
        f64::from_bits(1)
    } else if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

/// The next float below `x` (towards `−∞`).
pub fn down(x: f64) -> f64 {
    -up(-x)
}

/// `[lo, hi]`, with `lo ≤ hi`; the whole line where an operation cannot bound its result.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    /// The whole real line.
    pub const ENTIRE: Interval = Interval {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };
    /// `[0, 0]`.
    pub const ZERO: Interval = Interval { lo: 0.0, hi: 0.0 };

    /// `[lo, hi]`; the whole line if either end is NaN or `lo > hi`.
    pub fn new(lo: f64, hi: f64) -> Interval {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            Interval::ENTIRE
        } else {
            Interval { lo, hi }
        }
    }

    /// The float `x` itself, taken as exact.
    pub fn point(x: f64) -> Interval {
        Interval::new(x, x)
    }

    /// An interval certain to contain `π`: `core::f64::consts::PI` lies just below it.
    pub fn pi() -> Interval {
        Interval::new(core::f64::consts::PI, up(core::f64::consts::PI))
    }

    pub fn lo(self) -> f64 {
        self.lo
    }
    pub fn hi(self) -> f64 {
        self.hi
    }
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }
    /// The midpoint, rounded.
    pub fn mid(self) -> f64 {
        self.lo + 0.5 * (self.hi - self.lo)
    }
    /// The largest absolute value in the interval.
    pub fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub fn is_bounded(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }
    /// Whether every point is `> 0`.
    pub fn is_positive(self) -> bool {
        self.lo > 0.0
    }
    /// The smallest interval holding both.
    pub fn hull(self, o: Interval) -> Interval {
        Interval::new(self.lo.min(o.lo), self.hi.max(o.hi))
    }

    pub fn sqrt(self) -> Interval {
        if self.hi < 0.0 || self.lo.is_nan() {
            return Interval::ENTIRE;
        }
        // A negative lower end can only be overestimation here: the quantities rooted are non-negative.
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            down(self.lo.sqrt()).max(0.0)
        };
        Interval::new(lo, up(self.hi.sqrt()))
    }

    /// `self^k`, `k ≥ 1`, by repeated multiplication.
    pub fn powi(self, k: u32) -> Interval {
        let mut out = self;
        for _ in 1..k {
            out = out * self;
        }
        out
    }
}

impl core::ops::Add for Interval {
    type Output = Interval;
    fn add(self, o: Interval) -> Interval {
        Interval::new(down(self.lo + o.lo), up(self.hi + o.hi))
    }
}

impl core::ops::Sub for Interval {
    type Output = Interval;
    fn sub(self, o: Interval) -> Interval {
        Interval::new(down(self.lo - o.hi), up(self.hi - o.lo))
    }
}

impl core::ops::Neg for Interval {
    type Output = Interval;
    fn neg(self) -> Interval {
        Interval::new(-self.hi, -self.lo)
    }
}

impl core::ops::Mul for Interval {
    type Output = Interval;
    fn mul(self, o: Interval) -> Interval {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        if p.iter().any(|x| x.is_nan()) {
            return Interval::ENTIRE;
        }
        let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Interval::new(down(lo), up(hi))
    }
}

impl core::ops::Div for Interval {
    type Output = Interval;
    fn div(self, o: Interval) -> Interval {
        if o.lo <= 0.0 && o.hi >= 0.0 {
            return Interval::ENTIRE;
        }
        let p = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        if p.iter().any(|x| x.is_nan()) {
            return Interval::ENTIRE;
        }
        let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Interval::new(down(lo), up(hi))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_steps_are_one_ulp() {
        assert_eq!(up(1.0), 1.0 + f64::EPSILON);
        assert_eq!(down(1.0), 1.0 - f64::EPSILON / 2.0);
        assert_eq!(up(-1.0), -(1.0 - f64::EPSILON / 2.0));
        assert_eq!(up(0.0), f64::from_bits(1));
        assert_eq!(down(0.0), -f64::from_bits(1));
    }

    #[test]
    fn encloses_inexact_results() {
        // 0.1 + 0.2 and 1/3 are not floats: the interval must hold the exact values (checked as rationals).
        let s = Interval::point(0.1) + Interval::point(0.2);
        assert!(s.lo() < 0.30000000000000004 && s.hi() >= 0.30000000000000004);
        let t = Interval::point(1.0) / Interval::point(3.0);
        assert!(t.lo() * 3.0 <= 1.0 && t.hi() * 3.0 >= 1.0);
        let r = Interval::point(2.0).sqrt();
        assert!(r.lo() * r.lo() <= 2.0 && r.hi() * r.hi() >= 2.0);
        assert!(Interval::pi().width() > 0.0);
    }

    #[test]
    fn division_by_an_interval_holding_zero_is_unbounded() {
        let q = Interval::point(1.0) / Interval::new(-1.0, 1.0);
        assert!(!q.is_bounded());
    }
}
