//! [`Ball`] and [`BigF`] as scalars of `grkit-metric`, so the metrics, connection, curvature and geodesic equations
//! written there once run at 128 to 1024 bits.
//!
//! | scalar | what a `grkit-metric` result means |
//! |---|---|
//! | `Ball<W>` | certified: encloses the exact value for the metric whose parameters are exactly the stored `f64`s, at every point of the input ball. Holds for components, inverse, `∂g`, `Γ`, Riemann, Ricci, Kretschmann, the geodesic right-hand side and the invariants |
//! | `BigF<W>` | a deterministic P-bit float: digits, no proof. The only one of the two that the integrators take |
//!
//! Why a separate trait. `grkit_metric::real::Real` is by value with operators, because metrics are written as
//! formulae and must cost nothing in `f64`; [`crate::Scalar`] is by reference, because MPFR and Arb live on the
//! heap. Rust allows the bridge only in one of the two crates, and it belongs here: `grkit-metric` stays `no_std`
//! with no big integers. `Dd` and `Iv` are not bridged (they have no `sin` or `cos`), nor are `MpIv` and `ArbBall`
//! (not `Copy`).
//!
//! Why derivatives stay certified. A dual number over balls holds `v ∋ f(x)` and `d ∋ f′(x)`; each rule (for
//! example `d(uv) = u′v + uv′`) is a sum, product or quotient of enclosures of the exact factors, so by inclusion
//! its result encloses the exact derivative. A coordinate the metric does not depend on gives products with an
//! exact zero, which stay exactly zero, so `E = −p_t` and `L = p_φ` are conserved exactly.
//!
//! Why the integrators refuse a ball. Its radius would cover the rounding and not the truncation error, and so claim
//! too much:
//!
//! ```compile_fail,E0277
//! use grkit_metric::ode::{extrapolate, Options};
//! use grkit_prec::{Ball, Scalar};
//! let one = Ball::<4>::from_f64(1.0);
//! extrapolate(|y| *y, [one], one, Options::default(), |_| None, |_, _| {});
//! ```
//!
//! Parameters are `f64`, so `a = 0.9` means the binary number nearest 0.9. For exactly `a/M = 9/10` use the scale
//! freedom of the vacuum metrics: `M = 10`, `a = 9`, with every length ten times larger.
//!
//! Near a horizon the chart decides how many bits survive. Boyer–Lindquist components carry powers of `1/Δ`, so at
//! `r₊ + ε` the connection loses about `log₂(1/ε)` bits, Riemann twice that and the Kretschmann scalar five times
//! (the balls say so; nothing is lost silently). Kerr–Schild components are regular there and lose nothing extra.
//!
//! ```
//! use grkit_metric::{kerr_schild::bl_to_ks, metric::kretschmann, KerrNewman, KerrSchild};
//! use grkit_prec::{Ball, Scalar};
//! type B = Ball<8>; // 256 bits
//! let hole = KerrNewman::kerr(10.0, 9.0);
//! let (r_plus, _) = hole.horizons_in::<B>();
//! let r = r_plus + B::from_dyadic(1, -150); // no `f64` lies this close to the horizon
//! let (x, _) = bl_to_ks(&hole, &[B::zero(), r, B::from_f64(1.0), B::zero()]);
//! let k = kretschmann(&KerrSchild::kerr(10.0, 9.0), &x);
//! assert!(k.rel_bits() > 200.0); // proven bits
//! ```

use crate::{Ball, BigF, Scalar};
use core::ops::{Add, Div, Mul, Neg, Sub};
use grkit_metric::real::{Approximate, Real};

macro_rules! ops {
    ($t:ident) => {
        impl<const W: usize> Add for $t<W> {
            type Output = Self;
            fn add(self, o: Self) -> Self {
                Scalar::add(&self, &o)
            }
        }
        impl<const W: usize> Sub for $t<W> {
            type Output = Self;
            fn sub(self, o: Self) -> Self {
                Scalar::sub(&self, &o)
            }
        }
        impl<const W: usize> Mul for $t<W> {
            type Output = Self;
            fn mul(self, o: Self) -> Self {
                Scalar::mul(&self, &o)
            }
        }
        impl<const W: usize> Div for $t<W> {
            type Output = Self;
            fn div(self, o: Self) -> Self {
                Scalar::div(&self, &o)
            }
        }
        impl<const W: usize> Neg for $t<W> {
            type Output = Self;
            fn neg(self) -> Self {
                Scalar::neg(&self)
            }
        }
    };
}
ops!(Ball);
ops!(BigF);

impl<const W: usize> Real for Ball<W> {
    type Base = Self;
    fn cst(x: f64) -> Self {
        Scalar::from_f64(x)
    }
    fn lift(x: Self) -> Self {
        x
    }
    fn half_pi() -> Self {
        Self::pi_b().mul_2exp(-1)
    }
    fn val(self) -> f64 {
        self.mid_f64()
    }
    /// Only what the enclosure of the difference proves.
    fn at_least(self, o: Self) -> Option<bool> {
        let d = self.sub_b(&o);
        if d.is_zero() || d.is_pos() {
            Some(true)
        } else if Scalar::neg(&d).is_pos() {
            Some(false)
        } else {
            None
        }
    }
    fn is_zero(self) -> bool {
        !self.nan && self.m.is_zero() && self.r.is_zero()
    }
    fn sqrt(self) -> Self {
        self.sqrt_b()
    }
    fn sin(self) -> Self {
        self.sin_cos_b().0
    }
    fn cos(self) -> Self {
        self.sin_cos_b().1
    }
    fn sin_cos(self) -> (Self, Self) {
        self.sin_cos_b()
    }
}

impl<const W: usize> Real for BigF<W> {
    type Base = Self;
    fn cst(x: f64) -> Self {
        Scalar::from_f64(x)
    }
    fn lift(x: Self) -> Self {
        x
    }
    fn half_pi() -> Self {
        BigF(Ball::pi_b().mul_2exp(-1).mid_ball())
    }
    fn val(self) -> f64 {
        self.0.mid_f64()
    }
    /// From the midpoints; `Some(false)` for NaN, as in IEEE.
    fn at_least(self, o: Self) -> Option<bool> {
        let d = self.0.sub_b(&o.0);
        Some(!d.nan && !d.neg)
    }
    fn is_zero(self) -> bool {
        !self.0.nan && self.0.m.is_zero()
    }
    fn sqrt(self) -> Self {
        Scalar::sqrt(&self)
    }
    fn sin(self) -> Self {
        self.sin_cos().0
    }
    fn cos(self) -> Self {
        self.sin_cos().1
    }
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.0.sin_cos_b();
        (BigF(s.mid_ball()), BigF(c.mid_ball()))
    }
}

impl<const W: usize> Approximate for BigF<W> {}
