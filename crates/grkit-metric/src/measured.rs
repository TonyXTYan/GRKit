//! Holes whose mass, spin and charge are measured, and spacetime at a point known to an error bar.
//!
//! The spread itself is SRKit's `srkit-uncertain`: a value with its slopes and curvatures along independent sources of
//! error, so that correlations survive, and a flag where the linear σ should not be used. This module joins it to the
//! metrics in the two places where errors enter.
//!
//! **In the parameters.** [`MeasuredHole`] holds M, a and Q as [`Uncertain`] lengths and pushes them through any
//! function of a [`KerrNewman`], untouched. The spin that is measured is usually χ = a/M, so [`MeasuredHole::from_spin`]
//! forms a = χM: the error of M is then in both, and cancels where only their ratio matters.
//!
//! **In the coordinates.** [`Uncertain`] is a [`Real`], so metric, connection, curvature and the geodesic equations
//! take an uncertain point as it is, with exact derivatives. So does [`crate::geodesic::trace_wide`], which then carries
//! the spread of the starting point along the orbit (to first order this is geodesic deviation).
//!
//! ```
//! use grkit_metric::measured::MeasuredHole;
//! use srkit_uncertain::Uncertain;
//!
//! // M = 10.0 ± 0.5 (any unit of length), χ = 0.60 ± 0.05, independent
//! let [m, chi] = Uncertain::independent([10.0, 0.6], [0.5, 0.05]);
//! let hole = MeasuredHole::from_spin(m, chi);
//! let isco = hole.through(|h| [h.isco_kerr(true)]).out[0];
//! // in units of M the mass's 5% is gone, and only the spin's error is left
//! let ratio = isco / m;
//! assert!((ratio.v - 3.829).abs() < 1e-3);
//! assert!(ratio.d[0].abs() < 1e-14 && (ratio.sigma() - 0.209).abs() < 1e-3);
//! ```
//!
//! ## Where a linear σ fails here
//!
//! - **Near a horizon.** The static clock rate is `√(1 − 2M/r)`: within 3.5σ of the horizon it is flagged, and within
//!   2σ [`MeasuredHole::through`] gives NaN, because some of the spread is inside.
//! - **Near extremal spin.** The ISCO goes as `1 + (4(1 − χ))^⅓`, with infinite slope at χ = 1.
//! - **Near the critical ray.** The deflection goes as `−ln(b − b_c)`.
//!
//! Then use [`MeasuredHole::monte_carlo`]. It counts the draws whose answer is not finite. A closed form may go on where
//! the hole does not: [`KerrNewman::isco_kerr`] has a value for χ > 1, a naked singularity. If those draws should not
//! count, return NaN when [`KerrNewman::horizons`] does.
//!
//! ## Not a ball
//!
//! `grkit-prec`'s `Ball` encloses the exact value for given parameters: a proof about rounding. An [`Uncertain`] says how
//! far off the parameters may be, one σ, with one draw in three beyond it. Neither says anything of what the other does.

use crate::kerr_newman::KerrNewman;
use crate::real::{Approximate, Real};
use srkit_uncertain::{monte_carlo, through, Spread, Through, Uncertain};

/// `x` stands for its value with every slope carried along: [`Real::at_least`] and [`Real::val`] answer for the value at the
/// inputs' means.
impl<const N: usize> Real for Uncertain<N> {
    type Base = Self;
    #[inline]
    fn cst(x: f64) -> Self {
        Self::exact(x)
    }
    #[inline]
    fn lift(x: Self) -> Self {
        x
    }
    #[inline]
    fn half_pi() -> Self {
        Self::exact(core::f64::consts::FRAC_PI_2)
    }
    #[inline]
    fn val(self) -> f64 {
        self.v
    }
    #[inline]
    fn at_least(self, o: Self) -> Option<bool> {
        Some(self.v >= o.v)
    }
    #[inline]
    fn is_zero(self) -> bool {
        self == Self::exact(0.0)
    }
    #[inline]
    fn sqrt(self) -> Self {
        Uncertain::sqrt(self)
    }
    #[inline]
    fn sin(self) -> Self {
        Uncertain::sin(self)
    }
    #[inline]
    fn cos(self) -> Self {
        Uncertain::cos(self)
    }
}

/// The integrators take it: a spread claims no proof that a truncation error could break. They choose their steps by the
/// value alone, so the slopes are followed at the value's steps; run again at a smaller `rtol` to see their error.
impl<const N: usize> Approximate for Uncertain<N> {}

/// A Kerr–Newman hole with measured parameters: lengths, in one unit (geometrised, G = c = 1).
///
/// Take a length known exactly as the unit, such as the metre, and not the hole's own mass: a mass that is the unit has no
/// error left to propagate. SRKit's `systems::UnitSystem::geometrised` turns kilograms, or better GM, into metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeasuredHole<const N: usize> {
    /// Mass, GM/c².
    pub m: Uncertain<N>,
    /// Spin parameter a = J/(Mc).
    pub a: Uncertain<N>,
    /// Charge as a length (Gaussian).
    pub q: Uncertain<N>,
}

impl<const N: usize> MeasuredHole<N> {
    /// From the three lengths.
    pub fn new(m: Uncertain<N>, a: Uncertain<N>, q: Uncertain<N>) -> Self {
        Self { m, a, q }
    }

    /// Kerr, from the mass and the dimensionless spin χ = a/M.
    pub fn from_spin(m: Uncertain<N>, chi: Uncertain<N>) -> Self {
        Self::new(m, chi * m, Uncertain::exact(0.0))
    }

    /// Push the spread through any function of the hole: see `srkit_uncertain::through` for how. The results share the
    /// hole's sources, so they can be combined with each other and with the parameters.
    pub fn through<const L: usize>(
        &self,
        mut f: impl FnMut(KerrNewman) -> [f64; L],
    ) -> Through<N, L> {
        through(
            |[m, a, q]| f(KerrNewman::new(m, a, q)),
            &[self.m, self.a, self.q],
        )
    }

    /// The same for a function of the hole and `K` more uncertain numbers, such as a radius or a distance.
    pub fn through_with<const K: usize, const L: usize>(
        &self,
        more: &[Uncertain<N>; K],
        mut f: impl FnMut(KerrNewman, [f64; K]) -> [f64; L],
    ) -> Through<N, L> {
        // the sources themselves are the inputs, and everything is read off at the same point of them
        through(
            |xi: [f64; N]| {
                let hole = KerrNewman::new(self.m.at(&xi), self.a.at(&xi), self.q.at(&xi));
                f(hole, core::array::from_fn(|i| more[i].at(&xi)))
            },
            &unit_sources(),
        )
    }

    /// Sample a function of the hole and `K` more uncertain numbers: `buf.len()` draws, by `srkit_uncertain::monte_carlo`.
    /// Draws with no finite answer, such as the horizon of a hole with a² + Q² > M², are counted in `outside`.
    pub fn monte_carlo<const K: usize>(
        &self,
        more: &[Uncertain<N>; K],
        mut f: impl FnMut(KerrNewman, [f64; K]) -> f64,
        seed: u64,
        buf: &mut [f64],
    ) -> Spread {
        monte_carlo(
            |xi: [f64; N]| {
                let hole = KerrNewman::new(self.m.at(&xi), self.a.at(&xi), self.q.at(&xi));
                f(hole, core::array::from_fn(|i| more[i].at(&xi)))
            },
            &unit_sources(),
            seed,
            buf,
        )
    }
}

/// `ξ₁ … ξ_N` themselves.
fn unit_sources<const N: usize>() -> [Uncertain<N>; N] {
    Uncertain::independent([0.0; N], [1.0; N])
}
