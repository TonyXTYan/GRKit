//! Charts that cross horizons, for any static spherical metric with A·B = 1, and the time reverse of any metric.
//!
//! With dv = dt + dr/A the static metric −A dt² + dr²/A + C dΩ² becomes −A dv² + 2 dv dr + C dΩ², regular where
//! A = 0. Ingoing light has v = const. A body with E > 0 has v̇ = (E + ṙ)/A = 1/(E − ṙ), finite at every horizon it
//! falls through, so this one chart follows it from outside, through r₊ and r₋, to its turning point.
//!
//! Its time reverse has u = t − ∫dr/A instead, and there a body with E > 0 crosses horizons *outwards*, with
//! u̇ = 1/(E + ṙ). That is a white hole, and also the second half of the bounce through a charged hole.

use grkit_metric::metric::M4;
use grkit_metric::real::Real;
use grkit_metric::{Kottler, Metric, ReissnerNordstrom, StaticSpherical};

/// A static spherical metric with g_tt g_rr = −1.
pub trait Reciprocal: StaticSpherical {}
impl Reciprocal for ReissnerNordstrom {}
impl Reciprocal for Kottler {}
impl Reciprocal for crate::wormhole::BlackBounce {}

/// Ingoing Eddington–Finkelstein coordinates (v, r, θ, φ): −A dv² + 2 dv dr + C dΩ².
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eddington<S>(pub S);

impl<S: Reciprocal> Metric for Eddington<S> {
    const COORDS: [&'static str; 4] = ["v", "r", "theta", "phi"];
    const CHART: &'static str = "ingoing Eddington-Finkelstein";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let s = x[2].sin();
        let c = self.0.c(x[1]);
        let (z, one) = (T::cst(0.0), T::cst(1.0));
        [
            [-self.0.a(x[1]), one, z, z],
            [one, z, z, z],
            [z, z, c, z],
            [z, z, z, c * s * s],
        ]
    }
}

/// The time reverse of a metric: g′(x⁰, x) is g(−x⁰, x) with the signs of g₀ᵢ changed. The same geometry read
/// backwards, so it solves the same equations; a future horizon becomes a past one. `TimeReversed(Eddington(s))` is
/// the outgoing chart, u in place of v; `TimeReversed(KerrSchild)` is a rotating white hole.
/// ([`crate::Kruskal`] holds its own reverse, (U, V) → (−V, −U), and needs no wrapper.)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TimeReversed<M>(pub M);

impl<M: Metric> Metric for TimeReversed<M> {
    const COORDS: [&'static str; 4] = M::COORDS;
    const CHART: &'static str = M::CHART;
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let mut g = self.0.components(&[-x[0], x[1], x[2], x[3]]);
        for i in 1..4 {
            g[0][i] = -g[0][i];
            g[i][0] = -g[i][0];
        }
        g
    }
}
