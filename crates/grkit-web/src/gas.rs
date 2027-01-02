//! Gas for two labs to paint: thin discs round one hole ([`lens`](crate::lens)) and round two ([`grkit_methods::gas`]).
//!
//! **Brightness.** A disc that is fed evenly gives out the flux of Novikov and Thorne ([`page_thorne`]), and each point of it glows like a black body of the temperature
//! `T ∝ F^{1/4}`. Light that comes at `g` times its frequency is a black body's of `g T` ([`grkit_render::shift`]). How hot the hottest ring is does not follow from
//! anything here: real gas would be far hotter than what is drawn and shine in the ultraviolet or in X-rays.
//!
//! **Clumps** are invented, so that it can be seen to go round. Each goes round for ever at the speed that belongs to its own radius.

use grkit_methods::coalescence::Coalescence;
use grkit_methods::gas::{Gas, Lit, SIGMAS, WIDE};
use grkit_render::shift::{isco, keplerian, page_thorne};
use grkit_waves::noise::Dice;
use std::f64::consts::{PI, SQRT_2, TAU};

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

/// What gas without any clumps has in their place: about what there is of them on the whole.
pub const SMOOTH: f64 = 0.65;
/// What there is between the clumps when they stand out by `clumpy` times as much as usual, from 0 for smooth gas on.
pub fn between(clumpy: f64) -> f64 {
    (SMOOTH + clumpy * (BASE - SMOOTH)).max(0.0)
}
/// Optical depth straight through gas with a thickness, from above to below, where it is neither thinned out nor in a clump. Chosen.
pub const DEPTH: f64 = 1.0;
/// The power to which the clumps are taken there, so that they stand out in gas that one sees through.
pub const CLUMPY: f64 = 1.5;
/// By how much they lean with the height over the radius there, in `ln r` and in azimuth.
pub const LEANS: [f64; 2] = [0.5, 1.5];
/// The gas of a merger is thinned out from its inner edge to so many times that, and from so much of its outer edge on.
pub const SOFT: [f64; 2] = [1.2, 0.6];

/// A ray is not followed any further once less than this is let through.
pub const OPAQUE: f64 = 0.01;

/// From 0 at `a` to 1 at `b`, smoothly.
fn rise(a: f64, b: f64, v: f64) -> f64 {
    let u = ((v - a) / (b - a)).clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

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
    clumped_on(BASE, all, r, phi, t)
}
/// The same with `base` between the clumps.
pub fn clumped_on(base: f64, all: &[Clump], r: f64, phi: f64, t: f64) -> f64 {
    let l = libm::log(r);
    all.iter().fold(base, |sum, [at, turn, round, bright]| {
        let d = l - at;
        if d.abs() >= 3.0 * WIDTH {
            return sum;
        }
        let c = libm::cos(phi - turn - round * t + LEAN * d);
        sum + bright * libm::exp(SHORT * (c - 1.0) - d * d / (WIDTH * WIDTH))
    })
}

/// The disc round the hole of the lens, which does not spin, for an eye at rest at `r`: in `n` rows from the outer edge `to` inwards to `from`, evenly in
/// `√(from/r)`, the square of the temperature over the hottest one's, and the two parts `s` and `t` of the shift of its light. The
/// frequency is seen `1/(s − t sin θ k)` times as high, `θ` being the angle from the way to the hole and `k` the component along the
/// disc's axis of the normal of the ray's plane.
///
/// That is `g = √(1 − 3/r)/√(1 − 2/r_eye)/(1 − Ω λ)`: the angular momentum `λ` of the light about the axis, over its energy, is its impact
/// parameter `r_eye sin θ/√(1 − 2/r_eye)` times `k`.
///
/// The fourth number is for gas above the disc's plane that goes round as fast as the one below it: `u^t = (1 − 2/r − r² cos²b Ω²)^{−1/2}` at the
/// latitude `b` makes `1/g` smaller by the factor `1/√(1 + sin²b/(r − 3))`.
///
/// A piece `dφ` of the way of the light, about the hole, is for the gas there `r² dφ/(g r_eye sin θ)` long: that is `ν dλ` with `dφ/dλ = b/r²`.
///
/// A disc that begins further out than the last stable orbit, at `from`, is as hot everywhere as one that goes on inwards: only its inner part is gone.
///
/// The square of the temperature, because that is straight at the inner edge where the temperature itself goes as a root.
pub fn round_one(r_eye: f64, from: f64, to: f64, n: usize) -> Vec<[f64; 4]> {
    assert!(from >= isco(0.0), "no circle closer in is stable");
    let raised = 1.0 / libm::sqrt(1.0 - 2.0 / r_eye);
    let hot = (0..4000)
        .map(|k| page_thorne(0.0, from + (to - from) * k as f64 / 4000.0))
        .fold(0.0, f64::max);
    let low = libm::sqrt(from / to);
    (0..n)
        .map(|i| {
            let q = low + (1.0 - low) * i as f64 / (n - 1) as f64;
            let r = from / (q * q);
            // six and more, where there is always an orbit
            let r = r.max(from);
            let it = keplerian(0.0, r).expect("a circular orbit");
            [
                libm::sqrt((page_thorne(0.0, r) / hot).max(0.0)),
                it.ut / raised,
                it.ut * it.omega * r_eye,
                1.0 / (r - 3.0),
            ]
        })
        .collect()
}

/// What can be chosen of a merger's gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Chosen {
    /// How much of the room that the tides leave them the small discs fill, up to 1.
    pub room: f64,
    /// Where the ring ends, over where it begins.
    pub wide: f64,
    /// Whether there are small discs, and whether there is a ring.
    pub there: [bool; 2],
    /// [`DEPTH`] over again.
    pub depth: f64,
    /// By how much the clumps stand out, 1 being as usual.
    pub clumpy: f64,
    /// The angle by which all of it is inclined against the orbit, radians.
    pub lean: f64,
}
impl Chosen {
    pub const USUAL: Chosen = Chosen {
        room: 1.0,
        wide: WIDE,
        there: [true; 2],
        depth: DEPTH,
        clumpy: 1.0,
        lean: 0.0,
    };
}
/// Where a ring is that is not there: nothing in the picture comes so far.
const NOWHERE: f64 = 1e6;

/// The gas of a merger with what it is painted by.
pub struct Painted {
    pub gas: Gas,
    /// What was [chosen](Chosen) for it.
    pub chosen: Chosen,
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
        Painted::as_chosen(c, Chosen::USUAL)
    }
    pub fn as_chosen(c: &Coalescence, chosen: Chosen) -> Painted {
        let mut gas = Gas::sized(c, chosen.room, chosen.wide, chosen.lean);
        if !chosen.there[0] {
            gas.share = [0.0; 2];
        }
        if !chosen.there[1] {
            gas.ring = [NOWHERE, WIDE * NOWHERE];
        }
        let ([x, y], _) = c.separation(c.start);
        let apart = libm::hypot(x, y);
        let m = [c.model.m1, c.model.m2];
        // for an inclined disc as much of the spin as stands upright on it
        let chi = [c.model.chi1, c.model.chi2].map(|chi| gas.lean[0] * chi);
        let a = [chi[0] * m[0], chi[1] * m[1]];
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
            chosen,
            low: [
                libm::sqrt(gas.inner[0] / outer(0)),
                libm::sqrt(gas.inner[1] / outer(1)),
                libm::sqrt(gas.ring[0] / gas.ring[1]),
            ],
            hot: 1.0,
            chi,
            m,
            clumps: [small(0), small(1), ring],
        };
        for clump in it.clumps.iter_mut().flatten() {
            clump[3] *= chosen.clumpy;
        }
        it.hot = (0..3)
            .filter(|k| chosen.there[k / 2])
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
    /// What one bit of gas with the scale height `high` over the radius adds to what a ray has gathered on its way back from the eye, `long` being how long the ray's way through it is for the gas:
    /// `[light, warm, through]`, the light over that of the hottest gas, the same times its temperature over that one's, and how much of what is further back is let through. True while that is worth following.
    ///
    /// The equation of radiative transfer, `dI/dτ = S − I`, for a grey gas that shines as a black body does for as much light as it swallows, with the depth `dτ ∝ (e^{−(z/r)²/2h²} − e^{−9/2})/(h r) ν dλ`, which [ends](SIGMAS) at three scale heights.
    pub fn gather(
        &self,
        it: &Lit,
        long: f64,
        high: f64,
        shifted: bool,
        sum: &mut [f64; 3],
    ) -> bool {
        let inner = if it.which == 2 {
            self.gas.ring[0]
        } else {
            self.gas.inner[it.which]
        };
        let thinned =
            rise(inner, SOFT[0] * inner, it.r) * (1.0 - rise(SOFT[1] * it.outer, it.outer, it.r));
        let dense = clumped_on(
            between(self.chosen.clumpy),
            &self.clumps[it.which],
            it.r * libm::exp(LEANS[0] * it.rise),
            it.phi + LEANS[1] * it.rise,
            it.t,
        );
        let z = it.rise / high;
        // less what it is at the end of the layer, so that it ends there without an edge, and what that sums up to over all z
        let ends = libm::exp(-0.5 * SIGMAS * SIGMAS);
        let column = libm::sqrt(TAU) * libm::erf(SIGMAS / SQRT_2) - 2.0 * SIGMAS * ends;
        let depth = self.chosen.depth
            * thinned
            * libm::pow(dense, CLUMPY)
            * (libm::exp(-0.5 * z * z) - ends).max(0.0)
            * long
            / (column * high * it.r);
        let given = sum[2] * (1.0 - libm::exp(-depth));
        let t = libm::sqrt(self.warmth(it.which, it.r)) * if shifted { it.g } else { 1.0 };
        sum[0] += given * t.powi(4);
        sum[1] += given * t.powi(5);
        sum[2] *= libm::exp(-depth);
        sum[2] > OPAQUE
    }
    /// How bright the point that a ray shows is for its temperature.
    pub fn clumped(&self, it: &Lit) -> f64 {
        clumped_on(
            between(self.chosen.clumpy),
            &self.clumps[it.which],
            it.r,
            it.phi,
            it.t,
        )
    }
}
