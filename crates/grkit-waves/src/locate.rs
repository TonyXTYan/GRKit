//! Where on the sky a wave came from.
//!
//! **By the times.** A wave from the direction `n` comes `n·(a − b)/c` later to `b` than to `a`. So a measured gap puts the source on a circle round the line through the two detectors,
//! `n·e = cos θ = c·gap/|a − b|` ([`Ring`]). Gaps are not measured exactly, which makes it a band. A third detector adds two bands, and the three meet in two places, mirror images
//! of each other in the plane of the three detectors ([`crossings`]). Times alone can never tell which of the two it is.
//!
//! **By everything recorded** ([`search`]). A direction fixes more than the gaps: also how much of each polarisation each detector gets, and so how strongly each should have heard the wave, and with which phase.
//! If the shape of the signal is known, what is left unknown is how the source is turned, how far away it is and when the wave came. For each direction the likelihood of the recordings is summed over all of these,
//! with sources spread evenly in space. That is how the detectors' own quick maps are made (BAYESTAR: Singer and Price, PRD 93, 024013 (2016), arXiv:1508.03634); this is a smaller version of it, with the distance and the phase summed in closed form.

use crate::detector::Detector;
use crate::noise::Heard;
use crate::wave::Frame;
use crate::{cross, dot, length, sub, unit, C, V3};
use std::f64::consts::PI;

/// The directions from which a wave comes to `b` by `gap` seconds later than to `a`: a circle round `axis`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ring {
    pub axis: V3,
    /// Cosine of its angle from the axis. Beyond 1 there is no such direction: the gap is longer than light takes.
    pub cos: f64,
    /// How far `cos` is off if the gap is off by one standard deviation.
    pub sigma: f64,
}
impl Ring {
    pub fn new(a: &Detector, b: &Detector, gap: f64, sigma: f64) -> Ring {
        let d = sub(&a.at, &b.at);
        let l = length(&d);
        Ring {
            axis: unit(&d),
            cos: gap * C / l,
            sigma: sigma * C / l,
        }
    }
    /// The edges of the band of `k` standard deviations either way, as cosines, cut off at the axis.
    pub fn band(&self, k: f64) -> [f64; 2] {
        [
            (self.cos - k * self.sigma).clamp(-1.0, 1.0),
            (self.cos + k * self.sigma).clamp(-1.0, 1.0),
        ]
    }
    /// `n` points of the circle at that cosine.
    pub fn points(&self, cos: f64, n: usize) -> Vec<V3> {
        let s = libm::sqrt((1.0 - cos * cos).max(0.0));
        // any two directions across the axis
        let least = (0..3).fold(0, |m, i| {
            if libm::fabs(self.axis[i]) < libm::fabs(self.axis[m]) {
                i
            } else {
                m
            }
        });
        let mut e = [0.0; 3];
        e[least] = 1.0;
        let p = unit(&cross(&self.axis, &e));
        let q = cross(&self.axis, &p);
        (0..n)
            .map(|k| {
                let (y, x) = libm::sincos(2.0 * PI * k as f64 / n as f64);
                core::array::from_fn(|i| cos * self.axis[i] + s * (x * p[i] + y * q[i]))
            })
            .collect()
    }
}

/// The two directions that fit the gaps from the first detector to the second and to the third: solutions of
/// `n·d₁ = c·gap₁`, `n·d₂ = c·gap₂`, `|n| = 1`. `None` if there is none, as when noise has made the gaps impossible.
pub fn crossings(at: [&Detector; 3], gaps: [f64; 2]) -> Option<[V3; 2]> {
    let (d1, d2) = (sub(&at[0].at, &at[1].at), sub(&at[0].at, &at[2].at));
    let (g1, g2) = (C * gaps[0], C * gaps[1]);
    let normal = cross(&d1, &d2);
    let size = dot(&normal, &normal);
    // the part in the plane of the three, by the reciprocal basis
    let (p, q) = (cross(&d2, &normal), cross(&normal, &d1));
    let flat: V3 = core::array::from_fn(|i| (g1 * p[i] + g2 * q[i]) / size);
    let rest = 1.0 - dot(&flat, &flat);
    if !(rest >= 0.0) {
        return None;
    }
    let h = libm::sqrt(rest / size);
    Some([1.0, -1.0].map(|s| core::array::from_fn(|i| flat[i] + s * h * normal[i])))
}

// --- equal pieces of the sky ---------------------------------------------------------------------------------------------------------

/// The middle of a piece of the sky: HEALPix, nested numbering (Górski et al., ApJ 622, 759 (2005)). At `side` (a power of two) there are `12·side²` pieces of the same area, and piece `p`
/// is made of the pieces `4p` to `4p + 3` at twice the side.
pub fn piece(side: u32, p: u32) -> V3 {
    let each = side * side;
    let (face, mut rest) = ((p / each) as usize, p % each);
    let (mut x, mut y, mut bit) = (0u32, 0u32, 1u32);
    while rest > 0 {
        x += bit * (rest & 1);
        y += bit * ((rest >> 1) & 1);
        rest >>= 2;
        bit *= 2;
    }
    const RING: [i64; 12] = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4];
    const PHI: [i64; 12] = [1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7];
    let (n, x, y) = (i64::from(side), i64::from(x), i64::from(y));
    let ring = RING[face] * n - x - y - 1;
    let (nr, z, shift) = if ring < n {
        (ring, 1.0 - (ring * ring) as f64 / (3 * n * n) as f64, 0)
    } else if ring > 3 * n {
        let nr = 4 * n - ring;
        (nr, (nr * nr) as f64 / (3 * n * n) as f64 - 1.0, 0)
    } else {
        (
            n,
            (2 * n - ring) as f64 * 2.0 / (3 * n) as f64,
            (ring - n) & 1,
        )
    };
    let mut j = (PHI[face] * nr + x - y + 1 + shift) / 2;
    if j > 4 * n {
        j -= 4 * n;
    }
    if j < 1 {
        j += 4 * n;
    }
    let phi = (j as f64 - 0.5 * (shift + 1) as f64) * PI / (2 * nr) as f64;
    let s = libm::sqrt((1.0 - z * z).max(0.0));
    let (sp, cp) = libm::sincos(phi);
    [s * cp, s * sp, z]
}
/// The area of one piece, in square degrees.
pub fn area(side: u32) -> f64 {
    let d = 180.0 / PI;
    4.0 * PI * d * d / (12.0 * f64::from(side) * f64::from(side))
}

/// One detector's part in a [`search`].
pub struct Record<'a> {
    pub at: &'a Detector,
    /// What was recorded, noise and all.
    pub heard: &'a Heard,
    /// The two functions of time that make up the signal, each as this detector would hear it by itself at full strength, coming at `zero`.
    pub shapes: [&'a Heard; 2],
    /// The time at which the shapes come, on the clock of `when`, seconds.
    pub zero: f64,
    /// When the signal came, seconds, to about `sigma`.
    pub when: f64,
    pub sigma: f64,
    /// About how loud it was: its signal-to-noise ratio.
    pub ratio: f64,
}
/// What is known of a signal that is made of two functions `p` and `q`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Known {
    /// `h₊ = p`, `h× = q`, times a strength, in axes that may be turned by any angle.
    Shape,
    /// A binary in a round orbit whose tilt `ι` and phase can be anything: `p` and `q` are its two quadratures, and
    /// `h₊ = ½(1 + cos² ι) p`, `h× = cos ι q`.
    Binary,
}
/// Pieces of the sky with the share of the probability that each has.
#[derive(Clone, Debug, PartialEq)]
pub struct Sky {
    /// Side, number and share of each piece, the densest first. Shares add up to 1.
    pub pieces: Vec<(u32, u32, f64)>,
}
impl Sky {
    /// The fewest square degrees that hold the share `p` of the probability.
    pub fn area(&self, p: f64) -> f64 {
        let (mut sum, mut out) = (0.0, 0.0);
        for (side, _, share) in &self.pieces {
            if sum >= p {
                break;
            }
            sum += share;
            out += area(*side);
        }
        out
    }
    /// The share of the probability that is denser than at `n`: `n` is inside the area that holds `p` if this is below `p`. 1 where nothing is left of it.
    pub fn before(&self, n: &V3) -> f64 {
        // the piece that `n` is in, as good as: the one whose middle is nearest, against its width
        let near =
            |(side, p, _): &(u32, u32, f64)| length(&sub(n, &piece(*side, *p))) * f64::from(*side);
        let (at, off) = self
            .pieces
            .iter()
            .enumerate()
            .map(|(k, p)| (k, near(p)))
            .fold((0, f64::INFINITY), |m, v| if v.1 < m.1 { v } else { m });
        if off > 1.1 {
            return 1.0;
        }
        self.pieces[..at].iter().map(|p| p.2).sum()
    }
}

/// How finely to look first, however long the waves are.
const COARSE: u32 = 32;
/// Directions whose gaps are off by more standard deviations than this are left out.
const FAR: f64 = 6.0;
/// Only detectors that heard it at least so loudly have a say in that.
const CLEAR: f64 = 5.0;

/// The square of the signal-to-noise ratio, all detectors together, below which a match is left out of a [`search`].
pub const FAINT: f64 = 25.0;
/// The same, for the best match of all, below which a [`search`] gives nothing.
pub const FOUND: f64 = 36.0;

/// The match of a recording with both shapes over the time of arrival, as cubics between samples.
struct Matches {
    from: f64,
    step: f64,
    /// Values and slopes: `⟨x, p⟩`, `⟨x, q⟩`.
    rows: Vec<[f64; 4]>,
    /// `⟨p, p⟩`, `⟨p, q⟩`, `⟨q, q⟩`.
    gram: [f64; 3],
}
impl Matches {
    fn new(r: &Record, from: f64, to: f64) -> Matches {
        let w = 2.0 * PI * r.heard.bin();
        let mut gram = [0.0; 3];
        let mut terms = vec![];
        let size = |z: &[f64; 2]| z[0] * z[0] + z[1] * z[1];
        let [p, q] = r.shapes.map(|s| &s.x);
        let whole: f64 = p.iter().chain(q).map(size).sum();
        let mut top = 0.0;
        for (k, x) in r.heard.x.iter().enumerate() {
            let (a, b) = (p[k], q[k]);
            gram[0] += size(&a);
            gram[1] += a[0] * b[0] + a[1] * b[1];
            gram[2] += size(&b);
            if size(&a) + size(&b) > 1e-9 * whole {
                let with = |s: [f64; 2]| [x[0] * s[0] + x[1] * s[1], x[1] * s[0] - x[0] * s[1]];
                terms.push((w * k as f64, with(a), with(b)));
                if size(&a) + size(&b) > 1e-5 * whole {
                    top = w * k as f64;
                }
            }
        }
        // a third of a radian of the highest frequency that counts
        let n = (3.0 * top * (to - from)).ceil().max(8.0) as usize;
        let step = (to - from) / n as f64;
        let rows = (0..=n)
            .map(|i| {
                let t = from + step * i as f64;
                let mut row = [0.0; 4];
                for (w, a, b) in &terms {
                    // Re(z e^{iwt}) and its derivative
                    let (s, c) = libm::sincos(w * t);
                    row[0] += a[0] * c - a[1] * s;
                    row[1] += b[0] * c - b[1] * s;
                    row[2] -= w * (a[0] * s + a[1] * c);
                    row[3] -= w * (b[0] * s + b[1] * c);
                }
                row
            })
            .collect();
        Matches {
            from,
            step,
            rows,
            gram,
        }
    }
    fn at(&self, t: f64) -> [f64; 2] {
        let u = ((t - self.from) / self.step).clamp(0.0, (self.rows.len() - 1) as f64);
        let k = (u as usize).min(self.rows.len() - 2);
        let v = u - k as f64;
        let (a, b) = (&self.rows[k], &self.rows[k + 1]);
        core::array::from_fn(|i| {
            let (d, p, q) = (b[i] - a[i], self.step * a[i + 2], self.step * b[i + 2]);
            a[i] + v * (p + v * (3.0 * d - 2.0 * p - q + v * (p + q - 2.0 * d)))
        })
    }
}

/// The logarithm of a sum of exponentials, one after the other.
struct Sum(f64, f64);
impl Sum {
    fn add(&mut self, l: f64) {
        if l > self.0 {
            self.1 = self.1 * libm::exp(self.0 - l) + 1.0;
            self.0 = l;
        } else if l > self.0 - 40.0 {
            self.1 += libm::exp(l - self.0);
        }
    }
}

/// How likely each direction of the sky is, for what two detectors or more have recorded.
///
/// Every direction, every turn of the source and every place in space count the same beforehand. For a source at the strength `u` the logarithm of the likelihood is `uB − ½u²A`, with `B` the
/// match of all recordings with what they should hold and `A` the square of the signal-to-noise ratio at `u = 1`. The strength goes as one over the distance `D`, so its share beforehand is `du/u⁴`. That alone has no finite sum, because there is ever more
/// space farther out: space has to end somewhere. It is made to end where the integrand is least, beyond which a signal would be lost in the noise, and the sum is taken by Laplace's rule about where `uB − ½u²A − 4 ln u` is greatest,
/// `u = (B + √(B² − 16A))/2A`. Over the phase of a binary, `B` being the size of a complex match, comes `(2πuB)^{−1/2}` more. That is good to 9% from `B²/A` = [`FAINT`] on and to 2% from 50 on. A direction, turn and tilt whose match is fainter than that has no part in the sum,
/// and where none reaches [`FOUND`] nothing is said. Turns, tilts and the time of arrival are summed step by step.
///
/// Directions that are out by the times alone are not looked at. The rest is cut into pieces, `4^{-1}` of the area at a time down to `finest`, until they are narrower than the finest detail that the recordings can show. `None` if fewer than two detectors heard something, no direction fits, or the match is too faint.
pub fn search(all: &[Record], known: Known, finest: u32) -> Option<Sky> {
    let live: Vec<&Record> = all.iter().filter(|r| r.ratio > 1.0).collect();
    if live.len() < 2 {
        return None;
    }
    let loud = libm::sqrt(live.iter().map(|r| r.ratio * r.ratio).sum::<f64>());
    let lead = live
        .iter()
        .fold(live[0], |m, r| if r.ratio > m.ratio { r } else { m });
    let clear: Vec<&&Record> = live
        .iter()
        .filter(|r| r.ratio >= CLEAR.min(lead.ratio))
        .collect();
    let mut gaps = vec![];
    for i in 0..clear.len() {
        for j in 0..i {
            let (a, b) = (clear[j], clear[i]);
            gaps.push(Ring::new(
                a.at,
                b.at,
                b.when - a.when,
                libm::hypot(a.sigma, b.sigma),
            ));
        }
    }
    let width = |side: u32| libm::sqrt(4.0 * PI / 12.0) / f64::from(side);
    let fits = |side: u32, v: &V3| {
        gaps.iter()
            .all(|r| libm::fabs(dot(v, &r.axis) - r.cos) <= FAR * r.sigma + 0.8 * width(side))
    };
    // The thinnest band that any two of them draw, one standard deviation wide. A piece half as wide cannot hide it.
    let mut detail = f64::INFINITY;
    for i in 0..live.len() {
        for j in 0..i {
            let l = length(&sub(&live[i].at.at, &live[j].at.at)) / C;
            detail = detail.min(libm::hypot(live[i].sigma, live[j].sigma) / l);
        }
    }
    let mut side = COARSE;
    let mut left: Vec<u32> = (0..12 * side * side)
        .filter(|&p| fits(side, &piece(side, p)))
        .collect();
    while side < finest && width(side) > 0.8 * detail {
        side *= 2;
        left = left
            .into_iter()
            .flat_map(|p| 4 * p..4 * p + 4)
            .filter(|&p| fits(side, &piece(side, p)))
            .collect();
    }

    let mean: f64 = 1.0 / clear.iter().map(|r| 1.0 / (r.sigma * r.sigma)).sum::<f64>();
    let spread = libm::sqrt(mean);
    let matches: Vec<Matches> = live
        .iter()
        .map(|r| {
            let l = length(&sub(&r.at.at, &lead.at.at)) / C + 8.0 * lead.sigma + 4.0 * spread;
            Matches::new(r, lead.when - r.zero - l, lead.when - r.zero + l)
        })
        .collect();
    // half a turn of the axes brings a source back to itself, and for a binary a quarter only changes its phase
    let (turns, tilts): (Vec<[f64; 2]>, Vec<f64>) = {
        let n = if known == Known::Binary { 8 } else { 36 };
        let whole = if known == Known::Binary { 0.5 } else { 1.0 };
        (
            (0..n)
                .map(|k| {
                    let (s, c) = libm::sincos(2.0 * PI * whole * k as f64 / n as f64);
                    [c, s]
                })
                .collect(),
            if known == Known::Binary {
                (0..6).map(|k| f64::from(2 * k - 5) / 6.0).collect()
            } else {
                vec![1.0]
            },
        )
    };
    let strongest = core::cell::Cell::new(0.0f64);
    let likely = |v: &V3| {
        let frame = Frame::new(*v, 0.0);
        let patterns: Vec<[f64; 2]> = live.iter().map(|r| r.at.pattern(&frame)).collect();
        let early: Vec<f64> = live.iter().map(|r| dot(v, &r.at.at) / C).collect();
        let middle = mean
            * clear
                .iter()
                .map(|r| (r.when + dot(v, &r.at.at) / C) / (r.sigma * r.sigma))
                .sum::<f64>();
        let mut sum = Sum(f64::NEG_INFINITY, 0.0);
        for i in -3..=3 {
            let t = middle + spread * f64::from(i);
            let got: Vec<[f64; 2]> = matches
                .iter()
                .zip(&live)
                .zip(&early)
                .map(|((m, r), e)| m.at(t - e - r.zero))
                .collect();
            for [c, s] in &turns {
                for tilt in &tilts {
                    let (mut re, mut im, mut a) = (0.0, 0.0, 0.0);
                    for (k, m) in matches.iter().enumerate() {
                        // turning the axes by ψ turns (F₊, F×) by 2ψ
                        let [fp, fc] = patterns[k];
                        let (p, q) = (c * fp + s * fc, c * fc - s * fp);
                        let [g11, g12, g22] = m.gram;
                        if known == Known::Binary {
                            let (p, q) = (0.5 * (1.0 + tilt * tilt) * p, tilt * q);
                            // p·P(φ) + q·Q(φ), with P + iQ = (p-shape + i q-shape) e^{iφ}
                            re += p * got[k][0] + q * got[k][1];
                            im += q * got[k][0] - p * got[k][1];
                            a += (p * p + q * q) * 0.5 * (g11 + g22);
                        } else {
                            re += p * got[k][0] + q * got[k][1];
                            a += p * p * g11 + 2.0 * p * q * g12 + q * q * g22;
                        }
                    }
                    let b = if known == Known::Binary {
                        libm::hypot(re, im)
                    } else {
                        re
                    };
                    if !(b > 0.0 && a > 0.0) {
                        continue;
                    }
                    let square = b * b / a;
                    if square < FAINT {
                        continue;
                    }
                    strongest.set(strongest.get().max(square));
                    let u = 0.5 * (b + libm::sqrt(b * b - 16.0 * a)) / a;
                    let mut l = u * (b - 0.5 * u * a)
                        - 4.0 * libm::log(u)
                        - 0.5 * libm::log(a - 4.0 / (u * u));
                    if known == Known::Binary {
                        l -= 0.5 * libm::log(u * b);
                    }
                    sum.add(l);
                }
            }
        }
        sum.0 + libm::log(sum.1)
    };

    let mut pieces: Vec<(u32, u32, f64)> = left
        .into_iter()
        .map(|p| (side, p, likely(&piece(side, p))))
        .collect();
    let best = |all: &[(u32, u32, f64)]| all.iter().fold(f64::NEG_INFINITY, |m, p| m.max(p.2));
    if !best(&pieces).is_finite() {
        return None;
    }
    while side < finest && width(side) > 0.4 * detail {
        // inside of a piece the likelihood can still rise, by the square of its width against the detail
        let hidden = 0.5 * libm::pow(0.7 * width(side) / detail, 2.0);
        let keep = 12.0 + hidden.min(0.5 * loud * loud);
        let top = best(&pieces);
        let mut next = Vec::with_capacity(pieces.len());
        for (s, p, l) in pieces {
            if s == side && l > top - keep {
                for q in 4 * p..4 * p + 4 {
                    next.push((2 * side, q, likely(&piece(2 * side, q))));
                }
            } else {
                next.push((s, p, l));
            }
        }
        pieces = next;
        side *= 2;
    }
    if strongest.get() < FOUND {
        return None;
    }
    let top = best(&pieces);
    let mut total = 0.0;
    for (s, _, l) in &mut pieces {
        *l = libm::exp(*l - top);
        total += *l * area(*s);
    }
    pieces.sort_by(|a, b| b.2.total_cmp(&a.2));
    for (s, _, l) in &mut pieces {
        *l *= area(*s) / total;
    }
    Some(Sky { pieces })
}
