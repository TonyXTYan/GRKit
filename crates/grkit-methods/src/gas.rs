//! Gas round two holes that fall together: discs in the plane of their orbit. Approximate, and a picture to go with [`crate::coalescence`].
//!
//! Nothing here follows a fluid. What is taken from elsewhere is where gas can go round at all, and the rest follows from the metric:
//!
//! - **A small disc round each hole**, from the last stable orbit of that hole alone out to where the other one's tides tear gas away. That edge is taken as
//!   [`TIDES`] of the [Roche lobe](roche) (Frank, King & Raine 2002, §5.11), a share of the separation, so it closes in with the orbit. Once it is inside of the last
//!   stable orbit nothing can go round any more, and the small disc is gone: for equal masses without spin that is at a separation of 8.8 M. Simulations in full general relativity
//!   have the small discs go at about 8.7 M (Paschalidis, Bright, Ruiz & Gold 2021, arXiv:2102.06712, who take half the Hill radius: 0.35 of the separation where this has 0.34).
//! - **A ring round both**, outside of a gap of [`GAP`] separations that the holes keep clear (MacFadyen & Milosavljević 2008; Noble et al. 2012, arXiv:1204.1073). Its edge stays
//!   where it was at the beginning: gas drifts inwards on the time `r^{3/2}/(1.5 α (H/r)²)`, which for α = 0.1 and H/r = 0.1 is about 80,000 M at r = 25 M, and the fall from there takes about 1,400 M.
//!   Noble et al. see the edge fall behind like that. A thinner disc would have been left behind earlier, and further out.
//! - **Its motion** is a circle round its own hole as if that were alone, `Ω = √m/(r^{3/2} + a√m)`, carried along with the hole's velocity. The ring goes round the middle by the total mass.
//! - **The shift** `g = ν_seen/ν_emitted` of its light is that of two four-velocities and one photon in the metric of both holes. So it holds the pull of both, and their motion.
//!
//! All three may be inclined against the plane of the orbit by the same angle `i`, about the axis `x`. Round a hole without spin that is as good as in it. A hole's spin stands
//! upright on the orbit, and there an inclined circle is not an orbit: it precesses. To first order in the spin its last stable radius and its rate are those of the spin `a cos i`, and these are
//! taken. They are right at 0° and, for gas that goes round the other way, at 180°. Left out is the precession itself, by the spin and by the other hole's pull, which would warp such a disc.
//!
//! Discs and ring are flat, or have a thickness that is put in as a [`Layer`], with no account of what would hold it up.
//!
//! Left out: streams between the ring and the holes, gas that plunges, heat from the tides, the other hole's pull on a small disc's orbits, and the kick and the
//! loss of mass at the merger. Pairs of a few tens of Suns are expected to have no gas at all by then.

use crate::coalescence::{Coalescence, Two};
use grkit_metric::KerrNewman;

/// How much of its Roche lobe a small disc fills.
pub const TIDES: f64 = 0.9;
/// Radius of the gap in the ring, in separations.
pub const GAP: f64 = 2.0;
/// Outer edge of the ring against its inner one. It has to end somewhere, and this is only where the picture ends it.
pub const WIDE: f64 = 2.0;
/// A ray does not see gas closer to the eye than this, M: for an eye in the very plane of the ring.
pub const CLOSE: f64 = 0.1;

/// How many [scale heights](Layer::high) above and below the plane there is still gas of a [`Layer`].
pub const SIGMAS: f64 = 3.0;

/// Gas that has a thickness, for [`Coalescence::trace_through`]. Above and below the plane it goes round as fast as in it at the same distance from its hole.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    /// The height over the radius at which there is `e^{−1/2}` of the gas in the plane.
    pub high: f64,
    /// At how many points of each step of a ray it is looked up.
    pub parts: usize,
}

/// The radius of the sphere as large as the Roche lobe round a body of `q` times the other one's mass, over the separation (Eggleton 1983, good to 1%).
pub fn roche(q: f64) -> f64 {
    let c = libm::cbrt(q);
    0.49 * c * c / (0.6 * c * c + libm::log(1.0 + c))
}

/// Where there is gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// Radii of the last stable orbits round each hole with the orbit's sense, M, in Boyer and Lindquist's radius.
    pub inner: [f64; 2],
    /// Outer edges of the small discs, over the separation at that time.
    pub share: [f64; 2],
    /// From where to where the ring reaches, M from the middle.
    pub ring: [f64; 2],
    /// Cosine and sine of the angle by which all of it is inclined against the orbit, about the axis `x`.
    pub lean: [f64; 2],
}

/// A point of the gas that a ray shows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lit {
    /// 0 and 1 for the small disc round the heavier and the lighter hole, 2 for the ring.
    pub which: usize,
    /// Radius from its own hole or from the middle, M.
    pub r: f64,
    /// Azimuth there, as its own hole has it, in the plane of the gas from the axis `x` on.
    pub phi: f64,
    /// The height above the plane of the gas over that radius, which is 0 for gas without a thickness.
    pub rise: f64,
    /// The outer edge of that gas at that time, M.
    pub outer: f64,
    /// When the light set out, M.
    pub t: f64,
    /// Frequency as it is seen over that as it was sent out.
    pub g: f64,
}

impl Gas {
    /// The gas of a binary from its [`start`](Coalescence::start) on.
    pub fn new(c: &Coalescence) -> Gas {
        Gas::sized(c, 1.0, WIDE, 0.0)
    }
    /// The same with small discs that fill only the share `room` of what the tides leave them, and a ring that ends at `wide` times its inner edge, inclined by `lean` radians.
    pub fn sized(c: &Coalescence, room: f64, wide: f64, lean: f64) -> Gas {
        let (s, cos) = libm::sincos(lean);
        let m = &c.model;
        let last =
            |m: f64, chi: f64| KerrNewman::kerr(m, libm::fabs(chi) * m).isco_kerr(chi >= 0.0);
        let ([x, y], _) = c.separation(c.start);
        let gap = GAP * libm::hypot(x, y);
        Gas {
            inner: [last(m.m1, cos * m.chi1), last(m.m2, cos * m.chi2)],
            share: [m.m1 / m.m2, m.m2 / m.m1].map(|q| room * TIDES * roche(q)),
            ring: [gap, wide * gap],
            lean: [cos, s],
        }
    }
    /// The separation at which the small disc round hole `k` is gone.
    pub fn gone(&self, k: usize) -> f64 {
        self.inner[k] / self.share[k]
    }

    /// What lies at `x`, seen from the hole `k` in the frame that goes with it, in the axes of the gas: two in its plane and the one that it goes round.
    fn own(&self, two: &Two, k: usize, x: [f64; 3]) -> [f64; 3] {
        let v = two.v[k];
        let d = [x[0] - two.at[k][0], x[1] - two.at[k][1]];
        let gamma = 1.0 / libm::sqrt(1.0 - v[0] * v[0] - v[1] * v[1]);
        let q = gamma * gamma / (gamma + 1.0) * (v[0] * d[0] + v[1] * d[1]);
        self.turned([d[0] + q * v[0], d[1] + q * v[1], x[2]])
    }
    /// In the axes of the gas.
    fn turned(&self, x: [f64; 3]) -> [f64; 3] {
        let [c, s] = self.lean;
        [x[0], c * x[1] + s * x[2], c * x[2] - s * x[1]]
    }
    /// The height of `x` above the planes of the three, while the holes are at `two`.
    pub fn above(&self, two: &Two, x: [f64; 3]) -> [f64; 3] {
        [
            self.own(two, 0, x)[2],
            self.own(two, 1, x)[2],
            self.turned(x)[2],
        ]
    }
    /// The gas at the point `x` while the holes are at `two`: which, its radius, its azimuth, its height over that radius and its coordinate velocity. That of a [`Layer`] is less and less away from
    /// its plane, and this tells only whose it is.
    pub fn at(&self, two: &Two, x: [f64; 3]) -> Option<(usize, f64, f64, f64, [f64; 3])> {
        let [cos, sin] = self.lean;
        // a velocity in the plane of the gas, in the axes of the orbit
        let back = |w: [f64; 2]| [w[0], cos * w[1], sin * w[1]];
        let apart = libm::hypot(two.at[1][0] - two.at[0][0], two.at[1][1] - two.at[0][1]);
        for k in 0..2 {
            let (v, m, a) = (two.v[k], two.m[k], two.a[k]);
            let gamma = 1.0 / libm::sqrt(1.0 - v[0] * v[0] - v[1] * v[1]);
            let own = self.own(two, k, x);
            // Boyer and Lindquist's radius, as the metric has it
            let e = own[0] * own[0] + own[1] * own[1] + own[2] * own[2] - a * a;
            let r2 = 0.5 * (e + libm::sqrt(e * e + 4.0 * a * a * x[2] * x[2]));
            if !(r2 >= self.inner[k] * self.inner[k]) {
                continue;
            }
            let r = libm::sqrt(r2);
            if r > self.share[k] * apart {
                continue;
            }
            let root = libm::sqrt(m);
            let omega = root / (r * libm::sqrt(r) + cos * a * root);
            let w = back([-omega * own[1], omega * own[0]]);
            // the hole's velocity and this one, added as velocities are
            let along = v[0] * w[0] + v[1] * w[1];
            let c = 1.0 + gamma / (gamma + 1.0) * along;
            let by = 1.0 / (1.0 + along);
            let u = [
                by * (w[0] / gamma + c * v[0]),
                by * (w[1] / gamma + c * v[1]),
                by * w[2] / gamma,
            ];
            return Some((k, r, libm::atan2(own[1], own[0]), own[2] / r, u));
        }
        let r = libm::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
        (r >= self.ring[0] && r <= self.ring[1]).then(|| {
            let omega = 1.0 / (r * libm::sqrt(r));
            let own = self.turned(x);
            let u = back([-omega * own[1], omega * own[0]]);
            (2, r, libm::atan2(own[1], own[0]), own[2] / r, u)
        })
    }
}
