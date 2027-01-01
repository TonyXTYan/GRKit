//! Gas for two labs to paint: thin discs round one hole ([`lens`](crate::lens)) and round two ([`grkit_methods::gas`]).
//!
//! **Brightness.** A disc that is fed evenly gives out the flux of Novikov and Thorne ([`page_thorne`]), and each point of it glows like a black body of the temperature
//! `T ∝ F^{1/4}`. Light that comes at `g` times its frequency is a black body's of `g T` ([`grkit_render::shift`]). How hot the hottest ring is does not follow from
//! anything here: real gas would be far hotter than what is drawn and shine in the ultraviolet or in X-rays.
//!
//! **Clumps** are invented, so that it can be seen to go round. Each goes round for ever at the speed that belongs to its own radius.

use grkit_methods::coalescence::Coalescence;
use grkit_methods::gas::{Gas, Lit};
use grkit_render::shift::{isco, keplerian, page_thorne};
use grkit_waves::noise::Dice;
use std::f64::consts::{PI, TAU};

/// How many clumps a disc has.
pub const CLUMPS: usize = 48;
/// How wide a clump is, in `ln r`.
pub const WIDTH: f64 = 0.03;
/// How short it is along its way: it falls off as `exp(SHORT (cos Δφ − 1))`.
pub const SHORT: f64 = 7.0;
/// How far its inner side is ahead, radians for a whole unit of `ln r`, because that goes round faster.
pub const LEAN: f64 = 6.0;
/// What there is of the light between the clumps.
pub const BASE: f64 = 0.35;

/// `ln r`, its azimuth at the time 0, how fast it goes round, and how bright it is.
pub type Clump = [f64; 4];

/// Clumps between two radii, always the same ones for the same `seed`.
pub fn clumps(seed: u32, from: f64, to: f64, round: impl Fn(f64) -> f64) -> Vec<Clump> {
    let mut dice = Dice::new(seed);
    (0..CLUMPS)
        .map(|k| {
            let l =
                libm::log(from) + libm::log(to / from) * (k as f64 + dice.even()) / CLUMPS as f64;
            [
                l,
                TAU * dice.even(),
                round(libm::exp(l)),
                0.25 + 2.2 * dice.even() * dice.even(),
            ]
        })
        .collect()
}
/// The light at `(r, φ)` at the time `t`, against a smooth disc's.
pub fn clumped(all: &[Clump], r: f64, phi: f64, t: f64) -> f64 {
    let l = libm::log(r);
    all.iter().fold(BASE, |sum, [at, turn, round, bright]| {
        let d = l - at;
        let c = libm::cos(phi - turn - round * t + LEAN * d);
        sum + bright * libm::exp(SHORT * (c - 1.0) - d * d / (WIDTH * WIDTH))
    })
}

/// The disc round the hole of the lens, which does not spin, for an eye at rest at `r`: in `n` rows from the outer edge `to` inwards, evenly in
/// `√(6/r)`, the square of the temperature over the hottest one's, and the two parts `s` and `t` of the shift of its light. The
/// frequency is seen `1/(s − t sin θ k)` times as high, `θ` being the angle from the way to the hole and `k` the component along the
/// disc's axis of the normal of the ray's plane.
///
/// That is `g = √(1 − 3/r)/√(1 − 2/r_eye)/(1 − Ω λ)`: the angular momentum `λ` of the light about the axis, over its energy, is its impact
/// parameter `r_eye sin θ/√(1 − 2/r_eye)` times `k`.
///
/// The square of the temperature, because that is straight at the inner edge where the temperature itself goes as a root.
pub fn round_one(r_eye: f64, to: f64, n: usize) -> Vec<[f64; 3]> {
    let from = isco(0.0);
    let raised = 1.0 / libm::sqrt(1.0 - 2.0 / r_eye);
    let hot = (1..4000)
        .map(|k| page_thorne(0.0, from + (to - from) * k as f64 / 4000.0))
        .fold(0.0, f64::max);
    let low = libm::sqrt(from / to);
    (0..n)
        .map(|i| {
            let q = low + (1.0 - low) * i as f64 / (n - 1) as f64;
            let r = from / (q * q);
            // six and more, where there is always an orbit
            let it = keplerian(0.0, r).expect("a circular orbit");
            [
                libm::sqrt((page_thorne(0.0, r) / hot).max(0.0)),
                it.ut / raised,
                it.ut * it.omega * r_eye,
            ]
        })
        .collect()
}

/// The gas of a merger with what it is painted by.
pub struct Painted {
    pub gas: Gas,
    /// For the two small discs and the ring: `√(r_in/r)` at the outer edge when it begins, from which a table of it goes evenly to 1.
    pub low: [f64; 3],
    hot: f64,
    chi: [f64; 2],
    m: [f64; 2],
    /// The clumps of each, whose time is that of the metric.
    pub clumps: [Vec<Clump>; 3],
}
impl Painted {
    pub fn new(c: &Coalescence) -> Painted {
        let gas = Gas::new(c);
        let ([x, y], _) = c.separation(c.start);
        let apart = libm::hypot(x, y);
        let m = [c.model.m1, c.model.m2];
        let a = [c.model.chi1 * m[0], c.model.chi2 * m[1]];
        // a disc that is gone already keeps a hair's breadth, so that its table is one
        let outer = |k: usize| (gas.share[k] * apart).max(1.001 * gas.inner[k]);
        let small = |k: usize| {
            let root = libm::sqrt(m[k]);
            clumps(7 + k as u32, gas.inner[k], outer(k), |r| {
                root / (r * libm::sqrt(r) + a[k] * root)
            })
        };
        let ring = clumps(9, gas.ring[0], gas.ring[1], |r| 1.0 / (r * libm::sqrt(r)));
        let mut it = Painted {
            gas,
            low: [
                libm::sqrt(gas.inner[0] / outer(0)),
                libm::sqrt(gas.inner[1] / outer(1)),
                libm::sqrt(gas.ring[0] / gas.ring[1]),
            ],
            hot: 1.0,
            chi: [c.model.chi1, c.model.chi2],
            m,
            clumps: [small(0), small(1), ring],
        };
        it.hot = (0..3)
            .flat_map(|k| it.table(k, 2000))
            .fold(0.0, f64::max)
            .powi(2);
        it
    }
    /// The flux of each square M. What comes through the ring goes to the holes by their masses, so a small disc's is `f(r/m)/m`, `f` being that of a hole of mass 1.
    /// The ring's is the same law far from its hole, without the term for an inner edge on which nothing pulls, because both holes pull on this one.
    fn flux(&self, which: usize, r: f64) -> f64 {
        if which == 2 {
            3.0 / (8.0 * PI * r * r * r)
        } else {
            page_thorne(self.chi[which], r / self.m[which]) / self.m[which]
        }
    }
    /// The square of the temperature at `r`, over that of the hottest gas at the beginning.
    pub fn warmth(&self, which: usize, r: f64) -> f64 {
        libm::sqrt((self.flux(which, r) / self.hot).max(0.0))
    }
    /// That at `n` values of `√(r_in/r)`.
    pub fn table(&self, which: usize, n: usize) -> Vec<f64> {
        let from = if which == 2 {
            self.gas.ring[0]
        } else {
            self.gas.inner[which]
        };
        let low = self.low[which];
        (0..n)
            .map(|i| {
                let q = low + (1.0 - low) * i as f64 / (n - 1) as f64;
                self.warmth(which, from / (q * q))
            })
            .collect()
    }
    /// How bright the point that a ray shows is for its temperature.
    pub fn clumped(&self, it: &Lit) -> f64 {
        clumped(&self.clumps[it.which], it.r, it.phi, it.t)
    }
}
