//! The shape of a [`voyage`](crate::voyage)'s ship, and where a straight ray meets it.
//!
//! The ship stands in the flat inside of the bubble, or in flat space before the trip and after it, so every ray that meets it is straight there and the
//! meeting is a closed form: a quadratic for each cone, and a plane for the stern and for each pair of fins. All of it lies within the
//! ball of radius 1, and a voyage's `ship` says how large that ball is. The bow is at +x, the way the ship goes.
//!
//! The shape and the ink are invented.

use crate::bubble::first;
use crate::camera::{dot, unit};
use libm::{atan2, cos, fabs, floor, sin, sqrt};

/// What the ship looks like.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Hull {
    /// A ball of the whole radius, as in the films.
    #[default]
    Ball,
    /// A slender body of revolution with a pointed bow, a wider drive, four swept fins and a flat stern.
    Rocket,
}

/// The body's outline from the bow to the stern: place along the axis and radius there, with straight lines between.
pub const PROFILE: [[f64; 2]; 10] = [
    [0.98, 0.0],
    [0.86, 0.045],
    [0.7, 0.085],
    [0.5, 0.115],
    [0.28, 0.13],
    [-0.5, 0.13],
    [-0.6, 0.165],
    [-0.8, 0.165],
    [-0.84, 0.1],
    [-0.93, 0.145],
];
/// A fin, as four corners in the half-plane of axis and distance from it: where its front edge leaves the body, the tip's front, the tip's
/// back, and where its back edge comes home. The first and the last lie inside the body.
pub const FIN: [[f64; 2]; 4] = [[-0.2, 0.11], [-0.72, 0.42], [-0.9, 0.42], [-0.78, 0.08]];
/// Which way the two planes of the fins stand: 45° to either side of straight up.
const PLANES: [f64; 2] = [core::f64::consts::FRAC_PI_4, -core::f64::consts::FRAC_PI_4];
/// Nearer to the body than this a point is the body's and not a fin's.
const SEAM: f64 = 3e-3;
/// Where the lamp stands that the ink is shaded for.
pub const LAMP: [f64; 3] = [-0.3, -0.62, 0.72];

/// The body's radius at `x`, and how fast it grows forwards.
fn radius(x: f64) -> (f64, f64) {
    for w in PROFILE.windows(2) {
        let ([a, ra], [b, rb]) = (w[0], w[1]);
        if x >= b {
            let m = (ra - rb) / (a - b);
            return (rb + m * (x - b), m);
        }
    }
    (0.0, 0.0)
}

impl Hull {
    /// Where the ray `x + s c`, `|c| = 1`, first meets the hull from outside the unit ball: `s`, and the point.
    pub fn meet(self, x: &[f64; 3], c: &[f64; 3]) -> Option<(f64, [f64; 3])> {
        let near = first(x, c, 1.0)?;
        let at = |s: f64| core::array::from_fn(|i| x[i] + c[i] * s);
        if self == Hull::Ball {
            return Some((near, at(near)));
        }
        // from where it enters the ball, so that a far eye costs no figures
        let y: [f64; 3] = at(near);
        let mut best = f64::INFINITY;
        let mut take = |s: f64, good: bool| {
            if good && s >= 0.0 && s < best {
                best = s;
            }
        };
        let (a0, b0, c0) = (
            c[1] * c[1] + c[2] * c[2],
            y[1] * c[1] + y[2] * c[2],
            y[1] * y[1] + y[2] * y[2],
        );
        for w in PROFILE.windows(2) {
            let ([xa, ra], [xb, rb]) = (w[0], w[1]);
            let m = (ra - rb) / (xa - xb);
            let r = rb + m * (y[0] - xb); // the cone's radius where the ray begins, which can be below 0
            let (a, b, k) = (a0 - m * m * c[0] * c[0], b0 - m * r * c[0], c0 - r * r);
            let d = b * b - a * k;
            // straight at the point of the cone both roots are one, and rounding may leave d below 0
            if d < -1e-14 * b * b {
                continue;
            }
            let q = -(b + sqrt(d.max(0.0)).copysign(b));
            for s in [q / a, k / q] {
                let z = y[0] + c[0] * s;
                take(s, z >= xb && z <= xa + 1e-12);
            }
        }
        let [stern, wide] = PROFILE[PROFILE.len() - 1];
        let s = (stern - y[0]) / c[0];
        let p: [f64; 3] = core::array::from_fn(|i| y[i] + c[i] * s);
        take(s, p[1] * p[1] + p[2] * p[2] <= wide * wide);
        let [front, tip, back, home] = FIN;
        for a in PLANES {
            // the plane holds the axis and the direction (sin a, cos a) of y and z
            let (sa, ca) = (sin(a), cos(a));
            let s = -(y[1] * ca - y[2] * sa) / (c[1] * ca - c[2] * sa);
            let z = y[0] + c[0] * s;
            let h = fabs((y[1] + c[1] * s) * sa + (y[2] + c[2] * s) * ca);
            let edge = |p: [f64; 2], q: [f64; 2]| p[0] + (h - p[1]) * (q[0] - p[0]) / (q[1] - p[1]);
            take(
                s,
                h >= front[1] && h <= tip[1] && z <= edge(front, tip) && z >= edge(home, back)
                    || h < front[1] && h >= home[1] && z <= front[0] && z >= edge(home, back),
            );
        }
        best.is_finite()
            .then(|| (near + best, core::array::from_fn(|i| y[i] + c[i] * best)))
    }

    /// The ink of the [`Rocket`](Hull::Rocket) at a point of it: luminance, and temperature in K. A gold bow, a ring of lit windows, a white body with
    /// dark arrowheads that point forwards, a grey drive, blue fins, and a stern with a ring of lamps. The shade is painted on, for a lamp at [`LAMP`]: what a point sends out
    /// is the same in all directions, so its colour depends on the shift alone.
    pub fn ink(p: &[f64; 3]) -> [f64; 2] {
        let lamp = unit(LAMP);
        let h = sqrt(p[1] * p[1] + p[2] * p[2]);
        let (r, m) = radius(p[0]);
        if h > r + SEAM && p[0] > PROFILE[PROFILE.len() - 1][0] + SEAM {
            let side = fabs(-p[1] * lamp[2] + p[2] * lamp[1]) / h; // either side of a plate is as bright
            let rim = if h > FIN[1][1] - 0.05 { 1.5 } else { 1.0 };
            return [rim * (0.25 + 0.75 * side), 11000.0];
        }
        if p[0] < PROFILE[PROFILE.len() - 1][0] + SEAM {
            let lamps = h > 0.07 && h < 0.125;
            return if lamps { [1.9, 9000.0] } else { [0.06, 6000.0] };
        }
        let n = unit([-m, p[1] / h.max(1e-9), p[2] / h.max(1e-9)]);
        let shade = 0.16 + 0.84 * dot(&n, &lamp).max(0.0);
        if p[0] > 0.52 {
            return [1.25 * shade, 3600.0];
        }
        if p[0] < -0.5 {
            return [0.4 * shade, 6400.0];
        }
        // arrowheads: lines that fall back to either side of four places round the body
        let turn = atan2(p[1], p[2]) / core::f64::consts::FRAC_PI_2;
        let off = fabs(turn - floor(turn + 0.5));
        if p[0] > 0.38 && p[0] < 0.44 && 3.0 * turn - floor(3.0 * turn) < 0.6 {
            return [1.6, 5200.0];
        }
        let u = (p[0] + 0.3 * off) / 0.24;
        let dark = u - floor(u) < 0.4 && p[0] < 0.32;
        [if dark { 0.1 } else { 1.0 } * shade, 6400.0]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Inside the solid body, or on which side of a fin's plane: no intersections, only the outline.
    fn body(p: &[f64; 3]) -> bool {
        let h = sqrt(p[1] * p[1] + p[2] * p[2]);
        p[0] >= PROFILE[PROFILE.len() - 1][0] && p[0] <= PROFILE[0][0] && h <= radius(p[0]).0
    }
    /// The fins' outline by the sides of a convex polygon.
    fn fin(x: f64, h: f64) -> bool {
        let side =
            |a: [f64; 2], b: [f64; 2]| (b[0] - a[0]) * (h - a[1]) - (b[1] - a[1]) * (x - a[0]);
        let q = [
            side(FIN[0], FIN[1]),
            side(FIN[1], FIN[2]),
            side(FIN[2], FIN[3]),
            side(FIN[3], [FIN[0][0], FIN[3][1]]),
            side([FIN[0][0], FIN[3][1]], FIN[0]),
        ];
        q.iter().all(|&s| s >= 0.0)
    }

    /// The closed forms against a walk along the ray in small steps.
    #[test]
    fn a_walk_meets_it_at_the_same_place() {
        let (mut met, mut fins) = (0, 0);
        for i in 0..1500 {
            let (a, b) = (
                2.399963229728653 * i as f64,
                1.0 - (2.0 * i as f64 + 1.0) / 1500.0,
            );
            let from = [
                3.0 * b,
                3.0 * sqrt(1.0 - b * b) * cos(a),
                3.0 * sqrt(1.0 - b * b) * sin(a),
            ];
            let (u, v) = (0.9 * sin(7.7 * i as f64), 0.3 * cos(3.1 * i as f64));
            let to = [u, v, 0.3 * sin(5.3 * i as f64)];
            let c = unit(core::array::from_fn(|k| to[k] - from[k]));
            let got = Hull::Rocket.meet(&from, &c);
            let at = |s: f64| -> [f64; 3] { core::array::from_fn(|k| from[k] + c[k] * s) };
            let plane = |p: &[f64; 3], j: usize| if j == 0 { p[1] - p[2] } else { p[1] + p[2] };
            let step = 2e-4;
            let mut walk = None;
            let mut s = 1.9;
            while walk.is_none() && s < 4.1 {
                let (p, q) = (at(s), at(s + step));
                for j in 0..2 {
                    if plane(&p, j) * plane(&q, j) <= 0.0
                        && fin(q[0], sqrt(q[1] * q[1] + q[2] * q[2]))
                    {
                        walk = Some((s, true));
                    }
                }
                if body(&q) {
                    walk = Some((s, false));
                }
                s += step;
            }
            match (got, walk) {
                (Some((s, p)), Some((w, is_fin))) => {
                    // one that only grazes an edge may be missed by the walk, and then it meets what is behind
                    assert!(fabs(s - w) < 2.0 * step, "{i}: {s} {w} {p:?}");
                    assert!(dot(&p, &p) <= 1.0 + 1e-12);
                    met += 1;
                    fins += is_fin as usize;
                }
                (None, None) => {}
                // a graze
                (Some((s, p)), None) => assert!(!body(&at(s + step)), "{i}: {s} {p:?}"),
                (None, Some(w)) => panic!("{i}: missed {w:?}"),
            }
        }
        assert!(met > 600 && fins > 150, "{met} {fins}");
    }

    #[test]
    fn it_fits_its_ball_and_its_two_ends_differ() {
        for [x, h] in PROFILE.iter().chain(&FIN) {
            assert!(x * x + h * h < 1.0);
        }
        let on = |x: f64| {
            Hull::Rocket
                .meet(&[x, 0.0, 0.0], &[-x.signum(), 0.0, 0.0])
                .unwrap()
        };
        assert!(fabs(on(5.0).0 - 4.02) < 1e-7 && fabs(on(-5.0).0 - 4.07) < 1e-12);
        let bow = Hull::ink(&[0.9, 0.0, 0.03]);
        let stern = Hull::ink(&[-0.93, 0.0, 0.1]);
        assert!(bow[1] < 4000.0 && stern[1] > 8000.0);
        // its left and right are alike, and so are above and below but for the shade
        let (a, b) = (
            Hull::ink(&[0.1, 0.078, 0.104]),
            Hull::ink(&[0.1, -0.078, 0.104]),
        );
        assert_eq!(a[1], b[1]);
    }
}
