//! Gas that only falls: bodies without weight in the plane of two black holes' orbit, each on its own geodesic of the space round both ([`crate::nested`]). Approximate.
//!
//! [`crate::gas`] says where gas could go round. Here its motion is computed, with everything left out that gas has beyond falling: pressure, viscosity, heat, and light that pushes.
//! So the paths of two bodies may cross, where real gas would be stopped in a shock.
//!
//! **Gas has no pull of its own here**, because it has next to none. A disc that is fed steadily holds the feeding rate times the time in which gas drifts through it. At a tenth of the
//! Eddington rate round a million Suns that is about `1e-10` of the hole's mass for a disc a tenth as high as wide, and `1e-8` for a hundredth (`α = 0.1`, out to 50 M). So the discs
//! do not notice each other: each hole pulls at the other one's disc.
//!
//! **What is conserved.** Round one hole the energy `−p_t` and the angular momentum are. Round two nothing is, except where they are [held](crate::nested::Pair::Held) at one distance. Then everything is
//! the same again after any time for somebody who turns along, and [`jacobi`] stays what it was, `−p_t − Ω p_φ`. Far below light's speed it is `1 + C`, C being the constant that Jacobi
//! found for three bodies. `lean/GRKitChecks/Falling.lean` has the proof, and it is how the steps are measured here.

use crate::nested::{Body, Nested, Pair};

/// The time between two moments at which all bodies are, M.
pub const BLOCK: f64 = 4.0;
/// The radius of the horizon and that of the last stable orbit round a lonely hole without spin, by the circumference.
pub fn edges(m: f64) -> [f64; 2] {
    [2.0 * m, 6.0 * m]
}
/// A block is cut into halves at most so often for a body.
pub const DEEPEST: u32 = 6;
/// A step is at most so much of the time in which a circular orbit round the nearer hole turns by one radian.
pub const TURN: f64 = 0.1;

/// `−p_t − Ω p_φ`, which a body keeps round two holes that are held on a circle with the rate `Ω`.
pub fn jacobi(space: &Nested, omega: f64, b: &Body) -> f64 {
    space.flow(b).1 - omega * (b[0] * b[3] - b[1] * b[2])
}

/// The space round both holes at all the moments of one block at which a step of any length needs it.
#[derive(Clone, Debug)]
pub struct Block {
    /// From the block's start on, by half of the shortest step.
    moments: Vec<Nested>,
    /// How long the block is, M.
    pub long: f64,
}
impl Block {
    /// The block from `t` on.
    pub fn new(pair: &Pair, t: f64, long: f64) -> Block {
        let n = 2 << DEEPEST;
        let moments = (0..=n)
            .map(|i| pair.nested(t + long * i as f64 / n as f64))
            .collect();
        Block { moments, long }
    }
    /// The moments, every half of the shortest step.
    pub fn moments(&self) -> &[Nested] {
        &self.moments
    }
    /// Takes a body from the block's start to its end by the rule of Runge and Kutta, each step as long as the place allows, in halves of the block. If a hole swallows
    /// it on the way, that hole's number comes back.
    pub fn carry(&self, body: &mut Body) -> Option<usize> {
        let last = 1usize << DEEPEST;
        let least = self.long / last as f64;
        let mut i = 0;
        while i < last {
            let now = &self.moments[2 * i];
            if let Some(k) = now.within(body[0], body[1]) {
                return Some(k);
            }
            // the longest step that is allowed, and that begins where a step of its length can
            let longest = TURN * now.round(body[0], body[1]);
            let mut n = last;
            while n > 1 && (i % n != 0 || n as f64 * least > longest) {
                n /= 2;
            }
            let h = n as f64 * least;
            let along = |k: &Body, s: f64| -> Body { core::array::from_fn(|j| body[j] + s * k[j]) };
            let middle = &self.moments[2 * i + n];
            let k1 = now.flow(body).0;
            let k2 = middle.flow(&along(&k1, 0.5 * h)).0;
            let k3 = middle.flow(&along(&k2, 0.5 * h)).0;
            let k4 = self.moments[2 * (i + n)].flow(&along(&k3, h)).0;
            for j in 0..4 {
                body[j] += h / 6.0 * (k1[j] + 2.0 * (k2[j] + k3[j]) + k4[j]);
            }
            i += n;
        }
        self.moments[2 * last].within(body[0], body[1])
    }
}

/// A number from 0 up to 1 that is always the same for the same `n` (splitmix64).
fn random(n: u64) -> f64 {
    let mut z = n.wrapping_add(1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}
/// The radius in isotropic coordinates of the circle whose length is `2π rho` round a lonely hole of mass `m`.
pub fn isotropic(m: f64, rho: f64) -> f64 {
    0.5 * (rho - m + libm::sqrt((rho * (rho - 2.0 * m)).max(0.0)))
}

/// Gas at the beginning: a small disc round each hole and a ring round both, all of it spread evenly and going round in circles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Start {
    space: Nested,
    /// From where to where the small discs reach, M from their holes, the heavier first. Both edges are one where there is no room for a disc.
    pub discs: [[f64; 2]; 2],
    /// From where to where the ring reaches, M from the middle.
    pub ring: [f64; 2],
    /// Whether the gas goes round against the orbit.
    pub against: bool,
    /// The masses' shares multiplied, and how far apart the holes are.
    pair: [f64; 2],
}
impl Start {
    /// At the time `t`: small discs from the last stable orbits at `6m` out to `share` of the separation, for each hole, and a ring from `ring[0]` to `ring[1]` separations.
    /// The radii and the separation are those of [`Nested::drawn`].
    pub fn new(pair: &Pair, t: f64, share: [f64; 2], ring: [f64; 2], against: bool) -> Start {
        let space = pair.nested(t);
        let [one, other] = [0, 1].map(|k| space.0[k].at);
        let near = libm::hypot(other[0] - one[0], other[1] - one[1]);
        let apart = near + 1.0;
        let disc = |k: usize| {
            let inner = edges(space.0[k].m)[1];
            [inner, inner.max(share[k] * apart)]
        };
        Start {
            space,
            discs: [disc(0), disc(1)],
            ring: ring.map(|r| r * apart),
            against,
            pair: [space.0[0].m * space.0[1].m, near],
        }
    }
    /// How much room the gas `which` takes up, M²: 0 and 1 for the small discs, 2 for the ring.
    pub fn area(&self, which: usize) -> f64 {
        let [from, to] = self.edges(which);
        core::f64::consts::PI * (to * to - from * from)
    }
    fn edges(&self, which: usize) -> [f64; 2] {
        if which < 2 {
            self.discs[which]
        } else {
            self.ring
        }
    }
    /// To which gas body number `i` belongs. Every fourth is in the heavier hole's disc, every fourth in the lighter one's, and half of them are in the ring.
    pub fn which(i: u64) -> usize {
        ((i % 4) as usize).min(2)
    }
    /// Body number `i`. Any stretch of numbers fills the gas evenly, by a sequence of low discrepancy, so more can be added at any time. `None` where a hole has no disc.
    pub fn body(&self, i: u64) -> Option<Body> {
        let which = Start::which(i);
        let j = if which < 2 {
            i / 4
        } else {
            i / 4 * 2 + i % 4 - 2
        };
        // steps by the powers of 1/1.3247…, the root of x³ = x + 1, and off by about the distance to the next one at random, or the eye would see rows
        let share = |step: f64, salt: u64| {
            let u = 0.5
                + j as f64 * step
                + 0.5 * (random(2 * j + salt) - 0.5) / libm::sqrt(j as f64 + 1.0);
            u - libm::floor(u)
        };
        let [from, to] = self.edges(which);
        if !(to > from) {
            return None;
        }
        let u = share(0.754_877_666_246_692_7, 0);
        let r = libm::sqrt(from * from + u * (to * to - from * from));
        Some(self.circling(
            which,
            r,
            core::f64::consts::TAU * share(0.569_840_290_998_053_2, 1),
        ))
    }
    /// The body at the azimuth `phi` on the circle of radius `r` of the gas `which`. Round its hole it goes as if that were alone and at rest. Round both it goes by the pull of both
    /// averaged over a round, which is that of the whole mass and `¾ m₁m₂ (d/r)²` of it more.
    pub fn circling(&self, which: usize, r: f64, phi: f64) -> Body {
        self.carried(which, r, phi, 1.0)
    }
    /// The same where something else holds the body too, so that it goes round only `by` times as fast.
    fn carried(&self, which: usize, r: f64, phi: f64, by: f64) -> Body {
        let way = if self.against { -by } else { by };
        let (sin, cos) = libm::sincos(phi);
        let (at, w) = if which == 2 {
            let m = self.space.mass();
            let near = isotropic(m, r);
            let [both, d] = self.pair;
            let more = 1.0 + 0.75 * both * d * d / (near * near);
            let omega = way * libm::sqrt(m * more / (r * r * r));
            (
                [near * cos, near * sin],
                [-omega * near * sin, omega * near * cos],
            )
        } else {
            let m = self.space.0[which].m;
            let near = isotropic(m, r);
            let omega = way * libm::sqrt(m / (r * r * r));
            self.space.beside(
                which,
                [near * cos, near * sin],
                [-omega * near * sin, omega * near * cos],
            )
        };
        self.space.launch(at, w)
    }
    /// Gas as thick as `thick` times its radius at a place of the grid of [`crate::fluid`], and its momentum: the same discs and the same ring with edges that are soft over their own thickness, and
    /// going as fast as the pull and the pressure let it. Between them there is next to nothing.
    pub fn gas(&self, x: f64, y: f64, thick: f64) -> [f64; 3] {
        let holes = self.space.0.iter().enumerate().map(|(k, h)| {
            // where it is in the isotropic coordinates in which the hole rests: `Nested::beside` the other way round
            let e = [x - h.at[0], y - h.at[1]];
            let gamma = libm::sqrt(h.gamma);
            let q = gamma * gamma / (gamma + 1.0) * (h.own[0] * e[0] + h.own[1] * e[1]);
            let own = [0, 1].map(|i| h.long * (e[i] + q * h.own[i]));
            (k, h.m, own)
        });
        let mut best = ([crate::fluid::LEAST, 0.0, 0.0], crate::fluid::LEAST);
        for (which, m, at) in holes.chain([(2, self.space.mass(), [x, y])]) {
            let near = libm::hypot(at[0], at[1]);
            let [from, to] = self.edges(which);
            // the circumference over 2π. Inside of light's orbit at 3m nothing goes round
            let q = 1.0 + 0.5 * m / near;
            let r = near * q * q;
            if !(to > from && near > 2.0 * m && r > 3.5 * m) {
                continue;
            }
            let soft = |u: f64| {
                (
                    0.5 * (1.0 + libm::tanh(u / thick)),
                    0.5 * (1.0 - libm::tanh(u / thick)) * 2.0 / thick,
                )
            };
            let ((a, da), (b, db)) = (soft(libm::log(r / from)), soft(libm::log(to / r)));
            let d = a * b;
            // the balance of pull and pressure c² = h² m/r: v² = (m/r) (1 + h² (d ln D/d ln r − 1))
            let by = 1.0 + thick * thick * (da - db - 1.0);
            // as much to an area as it is drawn, in which a circle is as long as its radius says
            let d = d * q * q * (1.0 - 0.25 * m * m / (near * near));
            if d > best.1 {
                let it = self.carried(which, r, libm::atan2(at[1], at[0]), libm::sqrt(by.max(0.2)));
                // the far end of the ring's edge comes close to a hole, where nothing can go like that
                if !(it[2] + it[3]).is_finite() {
                    continue;
                }
                best = ([d, it[2], it[3]], d);
            }
        }
        best.0
    }
}
