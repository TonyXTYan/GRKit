//! Throats, in the crate's static spherical form −A dt² + B dr² + C dΩ². `r` runs over all reals and C never
//! vanishes, so both sides are in one chart. With the proper distance l (dl = √B dr), R = √C and Φ = ½ ln A this
//! is Morris & Thorne's metric; their shape function is b = R(1 − R_l²).
//!
//! These metrics are written down first and the matter is read off Einstein's equations. A throat is a minimum of
//! R, where 8π(ρ + p_l) = −2(R_ll − Φ_l R_l)/R = −2R_ll/R < 0: the null energy condition fails there, always.
//! Averaged along a radial ray between two flat ends it fails too, whatever A is:
//! ∮ = −2∫ (R_l/R)² dl/√A < 0 ([`null_energy`]).
//!
//! Speculative. No known matter does this in bulk, and an exact metric is not a stable one.

use grkit_metric::real::{Dual, Real};
use grkit_metric::StaticSpherical;
use grkit_num::integrate;
use libm::{fabs, sqrt};

const PI: f64 = core::f64::consts::PI;
const TOL: f64 = 1e-13;

/// Ultrastatic wormhole (A = B = 1) whose matter ends: flat space for |l| ≥ `a`, exactly.
///
/// R′ = (15/8)(x − ⅔x³ + ⅕x⁵), x = l/a, for |x| ≤ 1, and R′ = ±1 outside, so R″ = (15/8a)(1 − x²)² ≥ 0. R is three
/// times differentiable at the edge, so the stress is continuous, with one derivative. No tide along the way.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompactThroat {
    /// Areal radius of the throat.
    pub b0: f64,
    /// Proper half-length of the part that holds matter.
    pub a: f64,
}

impl CompactThroat {
    pub fn new(b0: f64, a: f64) -> Self {
        CompactThroat { b0, a }
    }
    /// ∫ρ dV over the matter, ∫4πR²ρ dl = −2b₀ + (355/1848) a: a shorter throat does not need less of it. This is not
    /// the mass seen from outside, which is zero on both sides.
    pub fn energy(&self) -> f64 {
        -2.0 * self.b0 + 355.0 / 1848.0 * self.a
    }
}

impl StaticSpherical for CompactThroat {
    const RADIAL: &'static str = "l";
    const NAME: &'static str = "compact-throat wormhole (proper radial distance)";
    fn a<T: Real>(&self, _l: T) -> T {
        T::cst(1.0)
    }
    fn b<T: Real>(&self, _l: T) -> T {
        T::cst(1.0)
    }
    fn c<T: Real>(&self, l: T) -> T {
        let (a, b0) = (T::cst(self.a), T::cst(self.b0));
        let edge = T::cst(11.0) / T::cst(16.0);
        let r = match (l.at_least(a), (-l).at_least(a)) {
            (Some(true), _) => b0 + l - a + edge * a,
            (_, Some(true)) => b0 - l - a + edge * a,
            (Some(false), Some(false)) => {
                let x = l / a;
                let x2 = x * x;
                b0 + a / T::cst(16.0) * x2 * (T::cst(15.0) - x2 * (T::cst(5.0) - x2))
            }
            // a ball that straddles the edge
            _ => T::cst(f64::NAN),
        };
        r * r
    }
}

/// Simpson & Visser's black bounce (2019): A = 1/B = 1 − 2M/√(r² + a²), C = r² + a². One family with three answers:
///
/// - a > 2M: no horizon, a wormhole that can be crossed both ways;
/// - a = 2M: the throat is a horizon, crossed one way only;
/// - 0 < a < 2M: a regular black hole. The throat is a moment, not a place: a body falls through r = +h, passes
///   r = 0, and comes out through r = −h into another universe, h = √(4M² − a²);
/// - a = 0: Schwarzschild.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BlackBounce {
    pub m: f64,
    pub a: f64,
}

impl BlackBounce {
    pub fn new(m: f64, a: f64) -> Self {
        BlackBounce { m, a }
    }
    /// |r| of the horizons, √(4M² − a²); NaN if there is none.
    pub fn horizon(&self) -> f64 {
        sqrt((2.0 * self.m - self.a) * (2.0 * self.m + self.a))
    }
}

impl StaticSpherical for BlackBounce {
    const RADIAL: &'static str = "r";
    const NAME: &'static str = "black bounce (Simpson-Visser)";
    fn a<T: Real>(&self, r: T) -> T {
        T::cst(1.0) - T::cst(2.0 * self.m) / self.c(r).sqrt()
    }
    fn b<T: Real>(&self, r: T) -> T {
        T::cst(1.0) / self.a(r)
    }
    fn c<T: Real>(&self, r: T) -> T {
        let a = T::Base::cst(self.a);
        r * r + T::lift(a * a)
    }
}

/// How the sphere and the clock rate change with proper distance l, where A, B > 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Shape {
    /// Areal radius R and its first two derivatives in l. A throat has R_l = 0 and R_ll > 0 (it flares out).
    pub r: f64,
    pub r_l: f64,
    pub r_ll: f64,
    /// Φ_l and Φ_ll, Φ = ½ ln A.
    pub phi_l: f64,
    pub phi_ll: f64,
}

/// Energy density and principal pressures for a static observer, in lengths⁻² (G = c = 1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matter {
    pub rho: f64,
    pub p_radial: f64,
    pub p_tangential: f64,
}

/// Relative acceleration per unit separation of two free neighbours, positive when they part.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tide {
    pub radial: f64,
    pub lateral: f64,
}

/// f, f′, f″ at `r`, by nested duals.
fn jet2(f: impl Fn(Dual<Dual<f64>>) -> Dual<Dual<f64>>, r: f64) -> [f64; 3] {
    let y = f(Dual {
        v: Dual::var(r),
        d: Dual::constant(1.0),
    });
    [y.v.v, y.v.d, y.d.d]
}

/// [`Shape`] at coordinate `r`: d/dl = B^{−½} d/dr.
pub fn shape<S: StaticSpherical>(s: &S, r: f64) -> Shape {
    let [rr, r1, r2] = jet2(|r| s.c(r).sqrt(), r);
    let [a, a1, a2] = jet2(|r| s.a(r), r);
    let [b, b1, _] = jet2(|r| s.b(r), r);
    let (f1, f2) = (a1 / (2.0 * a), a2 / (2.0 * a) - a1 * a1 / (2.0 * a * a));
    let bend = b1 / (2.0 * b);
    Shape {
        r: rr,
        r_l: r1 / sqrt(b),
        r_ll: (r2 - r1 * bend) / b,
        phi_l: f1 / sqrt(b),
        phi_ll: (f2 - f1 * bend) / b,
    }
}

impl Shape {
    /// Morris & Thorne's shape function b = R(1 − R_l²); b = R at a throat.
    pub fn shape_function(&self) -> f64 {
        self.r * (1.0 - self.r_l * self.r_l)
    }
    /// The matter that Einstein's equations ask for, as static observers see it:
    /// 8πρ = (1 − R_l²)/R² − 2R_ll/R, 8πp_l = (R_l² − 1)/R² + 2Φ_l R_l/R,
    /// 8πp_t = Φ_ll + Φ_l² + (Φ_l R_l + R_ll)/R.
    pub fn matter(&self) -> Matter {
        let k = (1.0 - self.r_l * self.r_l) / (self.r * self.r);
        let mix = self.phi_l * self.r_l / self.r;
        let bend = self.r_ll / self.r;
        let w = 1.0 / (8.0 * PI);
        Matter {
            rho: w * (k - 2.0 * bend),
            p_radial: w * (2.0 * mix - k),
            p_tangential: w * (self.phi_ll + self.phi_l * self.phi_l + mix + bend),
        }
    }
    /// 8π(ρ + p_l) = −2(R_ll − Φ_l R_l)/R. Negative means that the null energy condition fails for radial light.
    pub fn null_energy(&self) -> f64 {
        -2.0 * (self.r_ll - self.phi_l * self.r_l) / self.r
    }
    /// The tide felt by a body moving radially at speed `v` past static observers:
    /// radial −(Φ_ll + Φ_l²), lateral γ²(v²R_ll − Φ_l R_l)/R.
    pub fn tide(&self, v: f64) -> Tide {
        Tide {
            radial: -(self.phi_ll + self.phi_l * self.phi_l),
            lateral: (v * v * self.r_ll - self.phi_l * self.r_l) / (self.r * (1.0 - v) * (1.0 + v)),
        }
    }
}

/// ∫ f |dr| along the points of `path`, in either direction, by adaptive quadrature between neighbours. The quadrature samples
/// 15 points first, so a throat much shorter than the way to it can be stepped over: put a point of the path in it, and
/// one at every edge of the matter (±a for [`CompactThroat`]).
fn along(f: impl Fn(f64) -> f64, path: &[f64]) -> f64 {
    path.windows(2)
        .map(|w| integrate(&f, w[0].min(w[1]), w[0].max(w[1]), TOL).0)
        .sum()
}

/// ∫ 8πT_μν k^μ k^ν dλ along a radial ray of unit Killing energy that follows `path`, by quadrature:
/// ∫ 8π(ρ + p_l) √(B/A) |dr|. Over a whole wormhole it is −π/b₀ for Ellis and −π/a for the black bounce, whatever its
/// mass; for a compact throat it lies between −4/b₀ and 0.
pub fn null_energy<S: StaticSpherical>(s: &S, path: &[f64]) -> f64 {
    let f = |r: f64| shape(s, r).null_energy() * sqrt(s.b(r) / s.a(r));
    along(f, path)
}

/// Static time and the traveller's proper time along `path` at constant speed `v` past static observers
/// (Morris & Thorne's ship; it needs a small thrust where A varies). Quadrature.
pub fn cross_at_speed<S: StaticSpherical>(s: &S, path: &[f64], v: f64) -> (f64, f64) {
    let t = along(|r| sqrt(s.b(r) / s.a(r)), path) / v;
    let l = along(|r| sqrt(s.b(r)), path);
    (t, l / v * sqrt((1.0 - v) * (1.0 + v)))
}

/// Static time and proper time along `path` in free radial flight at energy `e` per unit mass, e² > A all the
/// way: dτ = √(AB/(e² − A)) dr, dt = (e/A) dτ. Quadrature.
pub fn cross_freely<S: StaticSpherical>(s: &S, path: &[f64], e: f64) -> (f64, f64) {
    let rate = |r: f64| {
        let a = s.a(r);
        sqrt(a * s.b(r) / (e * e - a))
    };
    (along(|r| rate(r) * e / s.a(r), path), along(rate, path))
}

/// Angle swept by equatorial light of impact parameter `b` = L/E that follows `path` without turning:
/// ∫ (b/C) √(B/(1/A − b²/C)) dr. Quadrature.
pub fn light_angle<S: StaticSpherical>(s: &S, path: &[f64], b: f64) -> f64 {
    let f = |r: f64| {
        let c = s.c(r);
        b / c * sqrt(s.b(r) / (1.0 / s.a(r) - b * b / c))
    };
    along(f, path)
}

/// Angle swept by light that crosses an Ellis wormhole from one infinity to the other, |b| < b₀:
/// 2(b/b₀) K(b/b₀), K with the modulus. Beside `EllisWormhole::deflection`, which is for b > b₀, where light turns back.
pub fn ellis_through_angle(b0: f64, b: f64) -> f64 {
    let k = b / b0;
    2.0 * k * grkit_metric::spherical::ellip_k(fabs(k))
}
