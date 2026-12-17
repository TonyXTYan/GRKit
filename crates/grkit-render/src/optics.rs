//! The demo's light: Fermat rays of a spherical index on flat isotropic coordinates, integrated by RK4.
//!
//! These are line-for-line ports of `src/exactlens.js` (`lensIndex`, `traceRay`, `discEdge`) and
//! `src/nullpath.js` (`nullPath`) in the first-person demo, kept in the same operation order so a frame rendered here
//! matches the Node one to rounding. Two indices of isotropic radius ρ (m = r_g):
//!
//! * patch: `n = 1 + 2m/ρ`, SRKit's gravity patch on special relativity (not general relativity);
//! * gr: `n = (1 + h)³/(1 − h)`, `h = m/2ρ`, exact Schwarzschild in isotropic coordinates, where light's spatial
//!   paths are Fermat rays of this index, coordinate time is `∫ n dσ` and a static observer's angles are the
//!   coordinate angles (conformal flatness).
//!
//! Their accuracy against the closed forms of `grkit-schwarzschild` and `grkit-match` is measured in
//! [`crate::sky`] and the crate's tests, not assumed.

use crate::js::{hypot2, hypot3};

/// Which index: SRKit's gravity patch or exact Schwarzschild.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// `n = 1 + 2m/ρ` (gravity patch on special relativity).
    Patch,
    /// `n = (1 + h)³/(1 − h)`, `h = m/2ρ` (Schwarzschild, isotropic coordinates).
    Gr,
}

impl Model {
    /// `"gr"` is GR, anything else the patch (as `lensIndex` reads it).
    pub fn parse(s: &str) -> Self {
        if s == "gr" {
            Model::Gr
        } else {
            Model::Patch
        }
    }
}

/// An index round a body of gravitational radius `m`.
#[derive(Clone, Copy, Debug)]
pub struct Index {
    /// patch or GR
    pub model: Model,
    /// gravitational radius `GM/c²` (m)
    pub m: f64,
}

impl Index {
    /// `lensIndex(model, m)`.
    pub fn new(model: Model, m: f64) -> Self {
        Index { model, m }
    }

    /// `n(ρ)`, as `lensIndex(...).n`.
    #[inline]
    pub fn n(&self, r: f64) -> f64 {
        match self.model {
            Model::Gr => {
                let h = self.m / (2.0 * r);
                let p = 1.0 + h;
                (p * p * p) / (1.0 - h)
            }
            Model::Patch => 1.0 + (2.0 * self.m) / r,
        }
    }

    /// `(n, (1/ρ) dn/dρ)` as both integrators compute them.
    #[inline]
    fn n_and_g(&self, hm: f64, r: f64) -> (f64, f64) {
        match self.model {
            Model::Gr => {
                let h = hm / r;
                let p = 1.0 + h;
                let q = 1.0 - h;
                (
                    (p * p * p) / q,
                    (-(p * p) * (4.0 - 2.0 * h) * h) / (q * q * r * r),
                )
            }
            Model::Patch => (1.0 + (2.0 * self.m) / r, (-2.0 * self.m) / (r * r * r)),
        }
    }
}

/// The end of a traced planar ray.
#[derive(Clone, Copy, Debug)]
pub struct RayEnd {
    /// last direction (unit)
    pub k: [f64; 2],
    /// whether it ended on the surface
    pub hit: bool,
    /// end position
    pub x: f64,
    /// end position
    pub y: f64,
    /// path length σ at the end
    pub sigma: f64,
    /// optical length ∫ n dσ
    pub t: f64,
}

/// `traceRay(S, R, ix, far, nodes, record, frac)`: a ray from the origin along +x past a body at `s` (radius
/// `radius`), recording the position at each path length in `nodes` (landed on exactly), until `σ = far` or the
/// surface. The step is `frac` of the distance to the centre (at least `0.02 R` from the surface).
pub fn trace_ray<F: FnMut(usize, f64, f64)>(
    s: [f64; 2],
    radius: f64,
    ix: &Index,
    far: f64,
    nodes: &[f64],
    mut record: F,
    frac: f64,
) -> RayEnd {
    let (mut x, mut y, mut kx, mut ky, mut sigma, mut t) =
        (0.0f64, 0.0f64, 1.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut j = 0usize;
    let (s0x, s0y) = (s[0], s[1]);
    let hm = 0.5 * ix.m;
    let acc = |px: f64, py: f64, qx: f64, qy: f64| -> (f64, f64, f64) {
        let dx = px - s0x;
        let dy = py - s0y;
        let r = (dx * dx + dy * dy).sqrt();
        let (nn, g) = ix.n_and_g(hm, r);
        let gx = g * dx;
        let gy = g * dy;
        let gt = gx * qx + gy * qy;
        ((gx - gt * qx) / nn, (gy - gt * qy) / nn, nn)
    };
    while j < nodes.len() && nodes[j] <= 0.0 {
        record(j, 0.0, 0.0);
        j += 1;
    }
    for _ in 0..200000 {
        let r = hypot2(x - s[0], y - s[1]);
        let mut h = frac * (r - radius).max(0.02 * radius);
        let target = if j < nodes.len() {
            nodes[j].min(far)
        } else {
            far
        };
        let mut land = false;
        if sigma + h >= target {
            h = target - sigma;
            land = true;
        }
        let hh = 0.5 * h;
        let (a1x, a1y, a1n) = acc(x, y, kx, ky);
        let k2x = kx + hh * a1x;
        let k2y = ky + hh * a1y;
        let (a2x, a2y, a2n) = acc(x + hh * kx, y + hh * ky, k2x, k2y);
        let k3x = kx + hh * a2x;
        let k3y = ky + hh * a2y;
        let (a3x, a3y, a3n) = acc(x + hh * k2x, y + hh * k2y, k3x, k3y);
        let k4x = kx + h * a3x;
        let k4y = ky + h * a3y;
        let (ax, ay, an) = acc(x + h * k3x, y + h * k3y, k4x, k4y);
        let h6 = h / 6.0;
        let xn = x + h6 * (kx + 2.0 * k2x + 2.0 * k3x + k4x);
        let yn = y + h6 * (ky + 2.0 * k2y + 2.0 * k3y + k4y);
        let mut nkx = kx + h6 * (a1x + 2.0 * a2x + 2.0 * a3x + ax);
        let mut nky = ky + h6 * (a1y + 2.0 * a2y + 2.0 * a3y + ay);
        let kl = (nkx * nkx + nky * nky).sqrt();
        nkx /= kl;
        nky /= kl;
        let tn = t + h6 * (a1n + 2.0 * a2n + 2.0 * a3n + an);
        let cx = xn - x;
        let cy = yn - y;
        let c2 = cx * cx + cy * cy;
        let uc = if c2 > 0.0 {
            (((s0x - x) * cx + (s0y - y) * cy) / c2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        if hypot2(xn - s0x, yn - s0y) <= radius
            || hypot2(x + uc * cx - s0x, y + uc * cy - s0y) <= radius
        {
            let dx = xn - x;
            let dy = yn - y;
            let fx = x - s[0];
            let fy = y - s[1];
            let a = dx * dx + dy * dy;
            let b = fx * dx + fy * dy;
            let c = fx * fx + fy * fy - radius * radius;
            let disc = (b * b - a * c).max(0.0);
            let u = (c / (-b + disc.sqrt())).clamp(0.0, 1.0);
            x += u * dx;
            y += u * dy;
            sigma += u * h;
            t += u * (tn - t);
            while j < nodes.len() {
                record(j, x, y);
                j += 1;
            }
            return RayEnd {
                k: [nkx, nky],
                hit: true,
                x,
                y,
                sigma,
                t,
            };
        }
        x = xn;
        y = yn;
        kx = nkx;
        ky = nky;
        sigma += h;
        t = tn;
        if land {
            while j < nodes.len() && nodes[j] <= sigma + 1e-12 {
                record(j, x, y);
                j += 1;
            }
            if sigma >= far - 1e-12 {
                break;
            }
        }
    }
    while j < nodes.len() {
        record(j, x, y);
        j += 1;
    }
    RayEnd {
        k: [kx, ky],
        hit: false,
        x,
        y,
        sigma,
        t,
    }
}

/// `discEdge(D, R, ix, far, frac)`: the viewing angle (from the centre's direction) of the last ray that ends on
/// the body seen from `d`, by 40 bisections; 0 inside the body.
pub fn disc_edge(d: f64, radius: f64, ix: &Index, far: f64, frac: f64) -> f64 {
    if d <= radius {
        return 0.0;
    }
    let mut lo = 0.0f64;
    let mut hi = libm::asin((radius / d).min(1.0)) + 0.5;
    let hits = |th: f64| {
        trace_ray(
            [d * libm::cos(th), d * libm::sin(th)],
            radius,
            ix,
            far.min(4.0 * d),
            &[],
            |_, _, _| {},
            frac,
        )
        .hit
    };
    while hits(hi) {
        hi = core::f64::consts::PI.min(hi + 0.5);
    }
    let mut k = 0;
    while k < 40 && hi - lo > 1e-10 {
        let m = 0.5 * (lo + hi);
        if hits(m) {
            lo = m;
        } else {
            hi = m;
        }
        k += 1;
    }
    lo
}

/// How a null path ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PathEnd {
    /// it entered the body
    Star,
    /// it reached `t_max` (or the node limit)
    Time,
}

/// `nullPath(...)`'s result: nodes `t[i]`, `x[3i..3i+3]`.
#[derive(Clone, Debug)]
pub struct NullPath {
    /// coordinate time at each node
    pub t: Vec<f64>,
    /// positions, three per node
    pub x: Vec<f64>,
    /// how it ended
    pub end: PathEnd,
    /// direction at the end
    pub k_end: [f64; 3],
}

impl NullPath {
    /// Number of nodes.
    pub fn n(&self) -> usize {
        self.t.len()
    }
}

/// A body at rest: centre, gravitational radius, radius, index model.
#[derive(Clone, Copy, Debug)]
pub struct Body {
    /// centre
    pub at: [f64; 3],
    /// gravitational radius
    pub rg: f64,
    /// surface radius (isotropic)
    pub radius: f64,
    /// patch or GR
    pub model: Model,
}

/// `nullPath(X0, k0, t0, star, tMax, { frac, maxNodes })`: light from `x0` at time `t0` along `k0` until `t_max` or
/// the body's surface, RK4 in σ with steps `frac` of the distance to the centre, the last landing on `t_max`.
pub fn null_path(
    x0: [f64; 3],
    k0: [f64; 3],
    t0: f64,
    body: &Body,
    t_max: f64,
    frac: f64,
    max_nodes: usize,
) -> NullPath {
    let c = body.at;
    let rg = body.rg;
    let rr = body.radius;
    let gr = body.model == Model::Gr;
    let hm = 0.5 * rg;
    let index = |r: f64| -> (f64, f64) {
        if !gr {
            return (1.0 + (2.0 * rg) / r, (-2.0 * rg) / (r * r * r));
        }
        let h = hm / r;
        let p = 1.0 + h;
        let q = 1.0 - h;
        (
            (p * p * p) / q,
            (-(p * p) * (4.0 - 2.0 * h) * h) / (q * q * r * r),
        )
    };
    let deriv = |x: [f64; 3], k: [f64; 3]| -> ([f64; 3], f64) {
        let d0 = x[0] - c[0];
        let d1 = x[1] - c[1];
        let d2 = x[2] - c[2];
        let r2 = d0 * d0 + d1 * d1 + d2 * d2;
        let r = r2.sqrt();
        let (nn, gk) = index(r);
        let g0 = gk * d0;
        let g1 = gk * d1;
        let g2 = gk * d2;
        let gt = g0 * k[0] + g1 * k[1] + g2 * k[2];
        (
            [
                (g0 - gt * k[0]) / nn,
                (g1 - gt * k[1]) / nn,
                (g2 - gt * k[2]) / nn,
            ],
            nn,
        )
    };
    let r_of = |p: [f64; 3]| hypot3(p[0] - c[0], p[1] - c[1], p[2] - c[2]);
    let mut ts: Vec<f64> = Vec::with_capacity(1024);
    let mut xs: Vec<f64> = Vec::with_capacity(3072);
    let mut x = x0;
    let kn = (k0[0] * k0[0] + k0[1] * k0[1] + k0[2] * k0[2]).sqrt();
    let mut k = [k0[0] / kn, k0[1] / kn, k0[2] / kn];
    let mut t = t0;
    let push = |ts: &mut Vec<f64>, xs: &mut Vec<f64>, t: f64, p: [f64; 3]| {
        ts.push(t);
        xs.extend_from_slice(&p);
    };
    push(&mut ts, &mut xs, t, x);
    if r_of(x) <= rr {
        return NullPath {
            t: ts,
            x: xs,
            end: PathEnd::Star,
            k_end: k,
        };
    }
    while t < t_max && ts.len() < max_nodes {
        let r = r_of(x);
        let mut h = frac * r;
        let n_here = index(r).0;
        let mut last = false;
        if t + h * n_here >= t_max {
            h = (t_max - t) / n_here;
            last = true;
        }
        let hh = 0.5 * h;
        let (a1, d1) = deriv(x, k);
        let x2 = [x[0] + hh * k[0], x[1] + hh * k[1], x[2] + hh * k[2]];
        let k2 = [k[0] + hh * a1[0], k[1] + hh * a1[1], k[2] + hh * a1[2]];
        let (a2, d2) = deriv(x2, k2);
        let x3 = [x[0] + hh * k2[0], x[1] + hh * k2[1], x[2] + hh * k2[2]];
        let k3 = [k[0] + hh * a2[0], k[1] + hh * a2[1], k[2] + hh * a2[2]];
        let (a3, d3) = deriv(x3, k3);
        let x4 = [x[0] + h * k3[0], x[1] + h * k3[1], x[2] + h * k3[2]];
        let k4 = [k[0] + h * a3[0], k[1] + h * a3[1], k[2] + h * a3[2]];
        let (a4, d4) = deriv(x4, k4);
        let h6 = h / 6.0;
        let mut xn = [0.0; 3];
        let mut kk = [0.0; 3];
        for i in 0..3 {
            xn[i] = x[i] + h6 * (k[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            kk[i] = k[i] + h6 * (a1[i] + 2.0 * a2[i] + 2.0 * a3[i] + a4[i]);
        }
        let kl = (kk[0] * kk[0] + kk[1] * kk[1] + kk[2] * kk[2]).sqrt();
        kk = [kk[0] / kl, kk[1] / kl, kk[2] / kl];
        let tn = t + h6 * (d1 + 2.0 * d2 + 2.0 * d3 + d4);
        if r_of(xn) <= rr {
            let d = [xn[0] - x[0], xn[1] - x[1], xn[2] - x[2]];
            let f = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
            let a = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            let b = f[0] * d[0] + f[1] * d[1] + f[2] * d[2];
            let cq = (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]) - rr * rr;
            let disc = (b * b - a * cq).max(0.0);
            let u = (cq / (-b + disc.sqrt())).clamp(0.0, 1.0);
            let xe = [x[0] + u * d[0], x[1] + u * d[1], x[2] + u * d[2]];
            let te = t + u * (tn - t);
            push(&mut ts, &mut xs, te, xe);
            return NullPath {
                t: ts,
                x: xs,
                end: PathEnd::Star,
                k_end: kk,
            };
        }
        x = xn;
        k = kk;
        t = tn;
        push(&mut ts, &mut xs, t, x);
        if last {
            break;
        }
    }
    NullPath {
        t: ts,
        x: xs,
        end: PathEnd::Time,
        k_end: k,
    }
}
