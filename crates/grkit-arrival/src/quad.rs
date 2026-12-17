//! Certified quadrature: an interval that contains `∫ₐᶜ g`, from Taylor series with a Lagrange remainder.
//!
//! On a cell `[a, c]` with centre `μ`, `g(μ + x) = Σ_{k<n} g_k(μ) xᵏ + g_n(ξ) xⁿ` with `ξ` in the cell. With
//! `n` even, `xⁿ ≥ 0`, so `∫ g_n(ξ(x)) xⁿ dx ∈ g_n([a, c]) · ∫ xⁿ dx`. The cell's enclosure is the polynomial
//! part integrated exactly (in interval arithmetic) plus that remainder. Error per cell is `O(hⁿ⁺¹)`.

use crate::interval::Interval;
use crate::taylor::{Tay, LEN, ORDER};

/// Most halvings of the range: cells no smaller than `2⁻³⁰` of it.
const MAX_DEPTH: u32 = 30;

fn cell(g: &impl Fn(Tay) -> Tay, a: f64, c: f64) -> Interval {
    let mu = a + 0.5 * (c - a);
    let at = g(Tay::var(Interval::point(mu)));
    let over = g(Tay::var(Interval::new(a, c)));
    let xl = Interval::point(a) - Interval::point(mu);
    let xh = Interval::point(c) - Interval::point(mu);
    let mut pl = xl;
    let mut ph = xh;
    let mut sum = Interval::ZERO;
    for k in 0..LEN {
        // pl = xlᵏ⁺¹, ph = xhᵏ⁺¹: ∫ xᵏ = (xhᵏ⁺¹ − xlᵏ⁺¹)/(k + 1)
        let moment = (ph - pl) / Interval::point((k + 1) as f64);
        let coef = if k < ORDER { at.0[k] } else { over.0[k] };
        sum = sum + coef * moment;
        pl = pl * xl;
        ph = ph * xh;
    }
    sum
}

fn adapt(
    g: &impl Fn(Tay) -> Tay,
    a: f64,
    c: f64,
    whole: Interval,
    rel: f64,
    depth: u32,
) -> Interval {
    if (whole.is_bounded() && whole.width() <= rel * whole.mag()) || depth == 0 {
        return whole;
    }
    let mu = a + 0.5 * (c - a);
    if mu <= a || mu >= c {
        return whole;
    }
    let left = cell(g, a, mu);
    let right = cell(g, mu, c);
    let halves = left + right;
    // Splitting no longer helps when the width comes from the parameters, not the cell size.
    if whole.is_bounded() && halves.width() > 0.9 * whole.width() {
        return halves;
    }
    adapt(g, a, mu, left, rel, depth - 1) + adapt(g, mu, c, right, rel, depth - 1)
}

/// An interval containing `∫ₐᶜ g(x) dx`, `a ≤ c`, aiming at relative width `rel`. `g` must be smooth on the
/// closed range (singularities only where the series cannot bound it, which shows as an unbounded result).
pub fn integrate(g: &impl Fn(Tay) -> Tay, a: f64, c: f64, rel: f64) -> Interval {
    if a == c {
        return Interval::ZERO;
    }
    let whole = cell(g, a, c);
    adapt(g, a, c, whole, rel, MAX_DEPTH)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encloses_known_integrals() {
        // ∫₀¹ 1/(1 + x²) = π/4
        let g = |x: Tay| Tay::constant(Interval::point(1.0)) / (x * x).shift(Interval::point(1.0));
        let v = integrate(&g, 0.0, 1.0, 1e-14);
        let quarter_pi = Interval::pi() / Interval::point(4.0);
        assert!(
            v.lo() <= quarter_pi.hi() && quarter_pi.lo() <= v.hi(),
            "{v:?}"
        );
        assert!(v.width() < 1e-13, "{v:?}");
        // ∫₁⁴ √x = 14/3
        let h = |x: Tay| x.sqrt();
        let w = integrate(&h, 1.0, 4.0, 1e-14);
        assert!(
            w.contains(14.0 / 3.0) || (w.mid() - 14.0 / 3.0).abs() < 1e-14,
            "{w:?}"
        );
        assert!(w.lo() < 14.0 / 3.0 + 1e-15 && w.hi() > 14.0 / 3.0 - 1e-15);
    }
}
