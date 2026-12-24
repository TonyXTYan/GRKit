//! Sign conventions of general relativity, made explicit.
//!
//! Three signs are free, and texts choose them differently. Misner, Thorne and Wheeler (inside front cover) name them so:
//!
//! | sign | fixes | by |
//! |---|---|---|
//! | S1 | the metric | `g = S1 · diag(−1, +1, +1, +1)` in a local inertial frame |
//! | S2 | Riemann | `R^ρ_σμν = S2 · (∂_μ Γ^ρ_νσ − ∂_ν Γ^ρ_μσ + Γ^ρ_μλ Γ^λ_νσ − Γ^ρ_νλ Γ^λ_μσ)` |
//! | S3 | Einstein's equation | `G_μν = S3 · 8πG/c⁴ · T_μν`, which makes `R_μν = S2 S3 · R^α_μαν` |
//!
//! GRKit is `(+, +, +)`, their own choice: [`Conventions::MTW`]. SRKit's flat metric has S1 = −1.
//!
//! ## What changes
//!
//! Coordinates and the matter are the same in every convention, so `T_μν` (energy density `T_tt > 0`) is too. Count the
//! signs in each definition, starting from GRKit's value:
//!
//! - `g_μν` and `g^μν` carry S1. `Γ` has one of each, so none is left; `R^ρ_σμν` is made of `Γ` and carries S2.
//! - Lowering the first index of Riemann brings in one `g`: S1 S2.
//! - `R_μν` contracts Riemann, which has its S2 already, with another S2 S3: S3. Then `R = g^μν R_μν` has S1 S3 and
//!   `G_μν = R_μν − ½ R g_μν` has S3, as Einstein's equation wants, since `T_μν` does not move.
//! - A momentum `p_μ = g_μν p^ν` has S1, and so has `g^μν p_μ p_ν = S1 · (−μ²)`. The Kretschmann scalar has two Riemanns and
//!   an even number of metrics: no sign.
//!
//! ```
//! use grkit_metric::conventions::{Conventions, Object};
//! use grkit_metric::{metric::ricci, Kottler, Metric};
//! // Schwarzschild-de Sitter in GRKit: R_μν = Λ g_μν
//! let h = Kottler::new(1.0, 1e-3);
//! let x = [0.0, 7.0, 1.1, 0.4];
//! let (r, g) = (ricci(&h, &x), h.components(&x));
//! assert!((r[1][1] - 1e-3 * g[1][1]).abs() < 1e-12);
//! // in Weinberg's convention the same space has R_μν = −Λ g_μν
//! let w = Conventions::WEINBERG;
//! let r_w = r[1][1] * w.sign(Object::Ricci);
//! let g_w = g[1][1] * w.sign(Object::Metric);
//! assert!((r_w + 1e-3 * g_w).abs() < 1e-12);
//! ```

/// The three signs. Each is +1 or −1.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Conventions {
    metric: i8,
    riemann: i8,
    einstein: i8,
}

/// What a sign is wanted for. Index positions matter, so they are part of the name.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Object {
    /// Coordinates `x^μ`, velocities `u^μ`, momenta `p^μ`, and proper time: the same in all.
    Vector,
    /// `p_μ`, `u_μ`. GRKit's `E = −p_t` becomes `E = −S1 p_t`.
    Covector,
    /// `g_μν`.
    Metric,
    /// `g^μν`.
    InverseMetric,
    /// `ds²`, `u·v`, `g^μν p_μ p_ν`: one metric between two vectors.
    Norm,
    /// `Γ^ρ_μν`: the same in all.
    Christoffel,
    /// `R^ρ_σμν`, as [`crate::metric::riemann`] returns it.
    Riemann,
    /// `R_ρσμν`.
    RiemannLowered,
    /// `R_μν`.
    Ricci,
    /// `R = g^μν R_μν`.
    RicciScalar,
    /// `G_μν = R_μν − ½ R g_μν`.
    Einstein,
    /// `R_ρσμν R^ρσμν`: the same in all.
    Kretschmann,
    /// `T_μν`: the same in all, with `T_tt` a positive energy density.
    StressEnergy,
}

impl Conventions {
    /// `(+, +, +)`: Misner, Thorne & Wheeler 1973, and GRKit. Also Wald, Carroll, and Hawking & Ellis.
    pub const MTW: Self = Self::from_signs(true, true, true);
    /// What this crate computes in.
    pub const GRKIT: Self = Self::MTW;
    /// `(+, −, −)`: Weinberg 1972.
    pub const WEINBERG: Self = Self::from_signs(true, false, false);
    /// `(−, +, +)`: Landau & Lifshitz, *The Classical Theory of Fields*; Peebles 1980.
    pub const LANDAU_LIFSHITZ: Self = Self::from_signs(false, true, true);
    /// `(−, +, −)`: Rindler; Peacock 1999.
    pub const RINDLER: Self = Self::from_signs(false, true, false);

    /// Any of the eight, each sign given as `true` for +1.
    pub const fn from_signs(metric: bool, riemann: bool, einstein: bool) -> Self {
        const fn s(plus: bool) -> i8 {
            if plus {
                1
            } else {
                -1
            }
        }
        Self {
            metric: s(metric),
            riemann: s(riemann),
            einstein: s(einstein),
        }
    }

    /// `(S1, S2, S3)`.
    pub const fn signs(self) -> (i8, i8, i8) {
        (self.metric, self.riemann, self.einstein)
    }

    /// +1 or −1: what to multiply GRKit's value of `object` by to have it in this convention. The same factor takes it
    /// back.
    pub const fn sign(self, object: Object) -> f64 {
        let (s1, s2, s3) = self.signs();
        let s = match object {
            Object::Vector | Object::Christoffel | Object::Kretschmann | Object::StressEnergy => 1,
            Object::Covector | Object::Metric | Object::InverseMetric | Object::Norm => s1,
            Object::Riemann => s2,
            Object::RiemannLowered => s1 * s2,
            Object::Ricci | Object::Einstein => s3,
            Object::RicciScalar => s1 * s3,
        };
        s as f64
    }

    /// The factor that takes `object` from this convention to `to`.
    pub const fn factor(self, to: Self, object: Object) -> f64 {
        self.sign(object) * to.sign(object)
    }
}
