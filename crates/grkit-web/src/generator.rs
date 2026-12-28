//! Energy out of a spinning black hole by Penrose's process, with light. `G = c = 1`, and lengths in units of the hole's mass now.
//!
//! A capsule of rest mass 1 falls in the plane of the hole's equator from rest far away, so its energy is 1. Somewhere it turns
//! into two flashes of light, back to back and equal in its own frame: with `u` its velocity and `n` a unit vector across it,
//!
//! `k₁ = (u + n)/2`,  `k₂ = (u − n)/2`.
//!
//! What a flash is worth far away is `−k·ξ`, `ξ = ∂_t`. Across `u` this vector has the length `√(E² + ξ·ξ) = √(2/r)` on the equator,
//! whatever the spin, so with `n` straight against it the first flash is worth the most that it can be:
//!
//! `E₁ = (1 + √(2/r))/2`,  `E₂ = 1 − E₁`.
//!
//! Inside the ergosphere, `r < 2`, that is more than the capsule was worth, and the hole pays: `E₂ < 0` falls in. It is √½ + ½
//! at `r = 1`, the most there is. The first flash has to get away for that. It starts out inwards if the capsule was falling, and
//! then gets away only if it still has a turning point ahead ([`Flash::escapes`]).
//!
//! Every formula here is for a capsule that weighs nothing against the hole. [`Hole::after`] then takes a share of the hole's mass for it.

use crate::orbits::{End, Row, Throw};
use grkit_metric::metric::{complete_momentum, raise, Metric};
use grkit_metric::KerrNewman;
use libm::sqrt;
use std::f64::consts::FRAC_PI_2;

/// The spin that a hole is kept at if it is fed more: about what a thin disc can bring it to (Thorne 1974). A test body's
/// numbers would carry it past 1, which nothing can.
pub const FASTEST: f64 = 0.998;

/// Where a fall is over: by a clock far away it would go on for ever, nearer and nearer to the horizon.
const CLOSE: f64 = 1e-5;

/// A flash of light, as seen from far away.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flash {
    /// In units of the capsule's own `mc²`. Below 0 the hole is worth less with it than without.
    pub energy: f64,
    pub momentum: f64,
    /// `dr/dλ` where it starts.
    pub out: f64,
}

/// A capsule that has fallen to `r` round a hole of spin `a`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Capsule {
    pub a: f64,
    /// Its angular momentum, in units of its own mass times the hole's.
    pub l: f64,
    pub r: f64,
    /// Whether it is on its way out again.
    pub out: bool,
}

impl Capsule {
    fn throw(&self) -> Throw {
        Throw {
            a: self.a,
            r: self.r,
            speed: 0.0,
            heading: 0.0,
        }
    }
    /// Its covector there. `None` where it cannot be.
    pub fn momentum(&self) -> Option<[f64; 4]> {
        let k = KerrNewman::kerr(1.0, self.a);
        let there = (0.0..1.0).contains(&self.a)
            && self.r > k.horizons().0
            && self.r.is_finite()
            && self.l.is_finite();
        if !there {
            return None;
        }
        let x = [0.0, self.r, FRAC_PI_2, 0.0];
        let way = if self.out { 1.0 } else { -1.0 };
        let p = complete_momentum(&k, &x, &[-1.0, 0.0, 0.0, self.l], 1, 1.0, way);
        // at its turning point rounding can leave nothing under the root
        if p[1].is_finite() {
            return Some(p);
        }
        let g = k.inverse_components(&x);
        let rest = 1.0 + g[0][0] - 2.0 * g[0][3] * self.l + g[3][3] * self.l * self.l;
        (rest.abs() < 1e-6 * g[0][0].abs()).then_some([-1.0, 0.0, 0.0, self.l])
    }
    /// Follows `p` from there until it is beyond `away` and going out, or [all but](CLOSE) at the horizon.
    fn follow(&self, p: [f64; 4], away: f64, rows: usize) -> (Vec<Row>, End) {
        let floor = KerrNewman::kerr(1.0, self.a).horizons().0 + CLOSE;
        self.throw().trace(p, usize::MAX, [floor, away], rows)
    }
    /// Its way from there, until it is out beyond `away` or swallowed.
    pub fn path(&self, away: f64, rows: usize) -> Option<(Vec<Row>, End)> {
        Some(self.follow(self.momentum()?, away, rows))
    }
    /// The covectors of both flashes, the one that is worth the most first.
    pub fn flashes(&self) -> Option<[[f64; 4]; 2]> {
        let k = KerrNewman::kerr(1.0, self.a);
        let x = [0.0, self.r, FRAC_PI_2, 0.0];
        let u = self.momentum()?;
        let g = k.components(&x);
        // ξ with its part along u taken off; its length is √(ξ·ξ + 1)
        let along = sqrt(g[0][0] + 1.0);
        let n: [f64; 4] = std::array::from_fn(|i| (u[i] - g[0][i]) / along);
        Some([1.0, -1.0].map(|s| std::array::from_fn(|i| 0.5 * (u[i] + s * n[i]))))
    }
    /// The same as they are seen from far away.
    pub fn split(&self) -> Option<[Flash; 2]> {
        let k = KerrNewman::kerr(1.0, self.a);
        let x = [0.0, self.r, FRAC_PI_2, 0.0];
        Some(self.flashes()?.map(|p| Flash {
            energy: -p[0],
            momentum: p[3],
            out: raise(&k, &x, &p)[1],
        }))
    }
    /// The way of the first flash, or of the second, until it is beyond `away` or swallowed.
    pub fn light(&self, which: usize, away: f64, rows: usize) -> Option<(Vec<Row>, End)> {
        let p = *self.flashes()?.get(which)?;
        // light goes the same way whatever its energy, so it is followed as light of about 1: the second flash can have next to none
        let size = p[0].abs() + p[3].abs() / self.r;
        Some(self.follow(p.map(|v| v / size), away, rows))
    }
    /// What becomes of both: what the station gets back, in units of the capsule's `mc²`, then the energy and the angular momentum that
    /// the hole gets. Far out both flashes can miss it, and outside the ergosphere the second can get away where the first does not.
    pub fn outcome(&self) -> Option<[f64; 3]> {
        Some(self.split()?.iter().fold([0.0; 3], |[back, e, l], f| {
            if f.escapes(self.a, self.r) {
                [back + f.energy, e, l]
            } else {
                [back, e + f.energy, l + f.momentum]
            }
        }))
    }
}

impl Flash {
    /// Whether this light gets away from `r`. Not if it is worth nothing or less: it cannot be far out at all.
    ///
    /// Its `(r² dr/dλ)²/r` is the cubic `E²r³ + (a²E² − L²)r + 2(L − aE)²`, nowhere below 0 where the light can be. It has one lowest
    /// point at `r > 0` or none. If the cubic is below 0 there, that is a wall: light outside it cannot fall in, and light inside cannot get out.
    /// If it is just 0, that is where light goes round for ever, and light on its way there never arrives: it does not get away either.
    pub fn escapes(&self, a: f64, r: f64) -> bool {
        let (e, l) = (self.energy, self.momentum);
        if !(e > 0.0) {
            return false;
        }
        let fall = l * l - a * a * e * e;
        let lowest = sqrt((fall / (3.0 * e * e)).max(0.0));
        let b = l - a * e;
        let there = lowest * (e * e * lowest * lowest - fall) + 2.0 * b * b;
        // the lowest point can lie inside the horizon, and then it holds nothing up
        let any = fall > 0.0 && lowest > KerrNewman::kerr(1.0, a).horizons().0;
        if self.out < 0.0 {
            any && there < 0.0 && lowest < r
        } else {
            !(any && there <= 0.0 && lowest > r)
        }
    }
}

/// The angular momentum of a capsule that goes round for ever, and where: `2(1 + √(1 − a))` at `(1 + √(1 − a))²`. With
/// less it falls in by itself, and with more it comes back out (Bardeen, Press and Teukolsky 1972).
pub fn brink(a: f64) -> (f64, f64) {
    let s = 1.0 + sqrt(1.0 - a);
    (2.0 * s, s * s)
}
/// The most that a capsule split like this can bring back from a hole of spin `a`, and from where: one on the brink that has just
/// begun to fall in, split at the last place from which its flash gets away. Above 1 from a spin of 0.7667. It is a bound that is come
/// near to and not reached, as the flash from the very place goes round for ever. It is less than `(1 + √(2/r))/2` at the light's own
/// circular orbit, which no flash reaches from here, and says nothing of other ways to draw on the spin.
pub fn best(a: f64) -> (f64, f64) {
    let (l, at) = brink(a);
    let gets = |r: f64| {
        let it = Capsule {
            a,
            l,
            r,
            out: false,
        };
        match it.split() {
            Some([one, _]) if one.escapes(a, r) => one.energy,
            _ => 0.0,
        }
    };
    let (mut lost, mut kept) = (KerrNewman::kerr(1.0, a).horizons().0, at);
    for _ in 0..60 {
        let r = 0.5 * (lost + kept);
        if gets(r) > 0.0 {
            kept = r;
        } else {
            lost = r;
        }
    }
    (gets(kept), kept)
}
/// How fast space itself is dragged round at `r`: the angular velocity `−g_tφ/g_φφ` of a body with no angular momentum.
pub fn dragged(a: f64, r: f64) -> f64 {
    let g = KerrNewman::kerr(1.0, a).components(&[0.0, r, FRAC_PI_2, 0.0]);
    -g[0][3] / g[3][3]
}
/// `M_irr/M = √((1 + √(1 − a²))/2)`: what no process can take out (Christodoulou 1970). The area of the horizon is `16π M_irr²`.
pub fn irreducible(a: f64) -> f64 {
    sqrt(0.5 * (1.0 + sqrt(1.0 - a * a)))
}

/// The hole that the station lives on, in units of the mass that it had at first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hole {
    pub mass: f64,
    /// `J/M²`.
    pub spin: f64,
}
impl Hole {
    /// The mass that can never come out, whatever is done from now on.
    pub fn locked(&self) -> f64 {
        self.mass * irreducible(self.spin)
    }
    /// The hole once it has taken in `energy` and `momentum` of capsules that together weigh `share`: both for a capsule of mass 1
    /// and in units of the hole's mass now.
    pub fn after(&self, share: f64, energy: f64, momentum: f64) -> Hole {
        let mass = self.mass + share * energy;
        let turn = self.spin * self.mass * self.mass + share * momentum * self.mass;
        Hole {
            mass,
            spin: (turn / (mass * mass)).clamp(0.0, FASTEST),
        }
    }
}
