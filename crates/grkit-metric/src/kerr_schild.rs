//! Kerr–Newman in Cartesian Kerr–Schild coordinates (t, x, y, z), regular
//! across the horizons, so a body or a ray can be followed inside.
//!
//! g_μν = η_μν + f l_μ l_ν with η = diag(−1, 1, 1, 1),
//! l_μ = (1, (rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r),
//! f = r² (2Mr − Q²)/(r⁴ + a² z²),
//! and r(x, y, z) > 0 the root of r⁴ − (ρ² − a²) r² − a² z² = 0, ρ² = x² + y² + z²
//! (Kerr & Schild 1965; Visser, "The Kerr spacetime", 2007, eq. 28 ff.).
//! l is null for both η and g, so det g = −1 everywhere.
//!
//! Relation to Boyer–Lindquist: x + iy = (r + ia) sinθ e^{iφ_K}, z = r cosθ,
//! dt_K = dt + (w/Δ) dr, dφ_K = dφ + (a/Δ) dr, w = 2Mr − Q²
//! ([`bl_to_ks`] gives the Jacobian of this map).

use crate::kerr_newman::KerrNewman;
use crate::metric::{Metric, M4};
use crate::real::{Dual, Real};

/// Kerr–Newman (Kerr for q = 0) in Cartesian Kerr–Schild coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KerrSchild {
    pub m: f64,
    pub a: f64,
    pub q: f64,
}

impl KerrSchild {
    pub fn new(m: f64, a: f64, q: f64) -> Self {
        KerrSchild { m, a, q }
    }
    pub fn kerr(m: f64, a: f64) -> Self {
        KerrSchild { m, a, q: 0.0 }
    }
    /// The same hole in Boyer–Lindquist coordinates.
    pub fn boyer_lindquist(&self) -> KerrNewman {
        KerrNewman::new(self.m, self.a, self.q)
    }
    /// Kerr–Schild r(x, y, z): r² = ½[ρ² − a² + √((ρ² − a²)² + 4a²z²)].
    pub fn radius<T: Real>(&self, x: &[T; 4]) -> T {
        let ab = T::Base::cst(self.a);
        let a2 = T::lift(ab * ab);
        let rho2 = x[1] * x[1] + x[2] * x[2] + x[3] * x[3];
        let d = rho2 - a2;
        let r2 = T::cst(0.5) * (d + (d * d + T::cst(4.0) * a2 * x[3] * x[3]).sqrt());
        r2.sqrt()
    }
    /// L_z = x p_y − y p_x, conserved (axisymmetry).
    pub fn lz<T: Real>(x: &[T; 4], p: &[T; 4]) -> T {
        x[1] * p[2] - x[2] * p[1]
    }
}

impl Metric for KerrSchild {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str = "Kerr-Schild (Cartesian)";

    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let r = self.radius(x);
        let a = T::cst(self.a);
        let (xx, yy, zz) = (x[1], x[2], x[3]);
        let ra = r * r + a * a;
        let l = [
            T::cst(1.0),
            (r * xx + a * yy) / ra,
            (r * yy - a * xx) / ra,
            zz / r,
        ];
        let q = T::Base::cst(self.q);
        let w = T::cst(2.0 * self.m) * r - T::lift(q * q);
        let f = r * r * w / (r * r * r * r + a * a * zz * zz);
        let mut g = [[T::cst(0.0); 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let eta = if i != j {
                    0.0
                } else if i == 0 {
                    -1.0
                } else {
                    1.0
                };
                g[i][j] = T::cst(eta) + f * l[i] * l[j];
            }
        }
        g
    }
}

/// Map a Boyer–Lindquist point (t, r, θ, φ) to Kerr–Schild (t, x, y, z),
/// taking t_K = t and φ_K = φ at this point (the offsets are constants
/// along the map's r-integration and do not matter for a stationary,
/// axisymmetric spacetime). Returns the point and the Jacobian
/// J[μ][ν] = ∂x_KS^μ/∂x_BL^ν, which maps vectors BL → KS; covectors go
/// KS → BL by p_BL = Jᵀ p_KS.
pub fn bl_to_ks<T: Real>(hole: &KerrNewman, xb: &[T; 4]) -> ([T; 4], M4<T>) {
    let (r, th, ph) = (xb[1], xb[2], xb[3]);
    let (a, q) = (T::cst(hole.a), T::cst(hole.q));
    let del = hole.delta(r);
    let w = T::cst(2.0 * hole.m) * r - q * q;
    // Cartesian part as a function of (r, θ, φ_K), differentiated by duals.
    let cart = |r: Dual<T>, th: Dual<T>, ph: Dual<T>| {
        let s = th.sin();
        let av = Dual::constant(a);
        [
            s * (r * ph.cos() - av * ph.sin()),
            s * (r * ph.sin() + av * ph.cos()),
            r * th.cos(),
        ]
    };
    let c = |v: T| Dual::constant(v);
    let dr = cart(Dual::var(r), c(th), c(ph));
    let dth = cart(c(r), Dual::var(th), c(ph));
    let dph = cart(c(r), c(th), Dual::var(ph));
    let pos = [xb[0], dr[0].v, dr[1].v, dr[2].v];
    // J = J_cart · J_shift, J_shift: (t, r, θ, φ) → (t_K, r, θ, φ_K).
    let mut j = [[T::cst(0.0); 4]; 4];
    j[0][0] = T::cst(1.0);
    j[0][1] = w / del;
    for i in 0..3 {
        // ∂x^i/∂r_BL = ∂x^i/∂r + ∂x^i/∂φ_K · a/Δ
        j[1 + i][1] = dr[i].d + dph[i].d * a / del;
        j[1 + i][2] = dth[i].d;
        j[1 + i][3] = dph[i].d;
    }
    (pos, j)
}
