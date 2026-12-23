//! `tools/lensslingshot-render.mjs`: a slingshot past the body (r_g 3 m, R 8 m) firing lasers at it, first person,
//! 150 frames. Units c = 1, metres, light-metres. The ship flies the patch's 1PN pull (`src/pull.js`) or the exact
//! Schwarzschild timelike geodesic; the lasers are null rays of the same model; each frame has its own table of rays
//! from the eye. Output per frame (Float32): `[hit, sky dir xyz, kfac, laser rgb]` per pixel, plus the lit points
//! for the map. `patch-local` boosts the camera and muzzle by `v n(r)` rather than `v`.

use crate::js::{cross, dot, hypot2, hypot3, nrm, sq, sub};
use crate::optics::{disc_edge, null_path, Body, Index, Model, PathEnd};
use crate::table::{Far, RayTable, Spec};
use rayon::prelude::*;

/// Floats per pixel.
pub const NF: usize = 8;
const NFR: usize = 150;
const DT_FR: f64 = 6.0;
const M: f64 = 3.0;
const R: f64 = 8.0;
const C: [f64; 3] = [0.0, 0.0, -40.0];
const B: f64 = 34.0;
const Z0: f64 = 160.0;
const V0: f64 = 0.4;
const TEND: f64 = 900.0;
const FIRE: f64 = 4.0;
const PULSE: f64 = 2.0;
const MUZZLE: f64 = 15.0;
const TMAX: f64 = 380.0;
const SPACING: f64 = 0.15;
const CLIP: f64 = 230.0;
const CELL: f64 = 1.0;
const FOV: f64 = 100.0;

/// The ship's path, every 0.25 light-m.
#[derive(Default)]
pub struct ShipPath {
    /// time
    pub t: Vec<f64>,
    /// x from the body
    pub x: Vec<f64>,
    /// z from the body
    pub z: Vec<f64>,
    /// velocity (static frame)
    pub vx: Vec<f64>,
    /// velocity (static frame)
    pub vz: Vec<f64>,
    /// proper time
    pub tau: Vec<f64>,
}

impl ShipPath {
    fn rec(&mut self, t: f64, x: f64, z: f64, vx: f64, vz: f64, tau: f64) {
        self.t.push(t);
        self.x.push(x);
        self.z.push(z);
        self.vx.push(vx);
        self.vz.push(vz);
        self.tau.push(tau);
    }
}

/// `src/pull.js` `accel(X, v, S, mu, c = 1, order = 1)` with the star at the origin.
fn accel(x: [f64; 3], v: [f64; 3], mu: f64) -> [f64; 3] {
    let d = [x[0] + -1.0 * 0.0, x[1] + -1.0 * 0.0, x[2] + -1.0 * 0.0];
    let r = dot(d, d).sqrt();
    let ir = 1.0 / r;
    let n = [d[0] * ir, d[1] * ir, d[2] * ir];
    let k = mu / (r * r);
    let c2 = 1.0;
    let s = -k * (1.0 - (4.0 * mu) / (r * c2) + dot(v, v) / c2);
    let kk = (4.0 * k * dot(n, v)) / c2;
    [
        n[0] * s + kk * v[0],
        n[1] * s + kk * v[1],
        n[2] * s + kk * v[2],
    ]
}

/// The ship's flight and its periapsis `(r, t)`.
pub fn ship_path(gr: bool) -> (ShipPath, f64, f64) {
    let mut path = ShipPath::default();
    let (mut per_r, mut per_t) = (1e9, 0.0);
    if !gr {
        let (mut x, mut v) = ([B, 0.0, Z0], [0.0, 0.0, -V0]);
        let (mut t, mut tau, mut next) = (0.0f64, 0.0f64, 0.0f64);
        let dt = 0.01;
        let f = |x: [f64; 3], v: [f64; 3]| accel(x, v, M);
        let lin =
            |a: [f64; 3], s: f64, b: [f64; 3]| [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];
        while t <= TEND + 1.0 {
            if t >= next - 1e-9 {
                path.rec(t, x[0], x[2], v[0], v[2], tau);
                next += 0.25;
            }
            let r = hypot3(x[0], x[1], x[2]);
            if r < per_r {
                per_r = r;
                per_t = t;
            }
            let (k1v, k1x) = (f(x, v), v);
            let (x2, v2) = (lin(x, 0.5 * dt, k1x), lin(v, 0.5 * dt, k1v));
            let (k2v, k2x) = (f(x2, v2), v2);
            let (x3, v3) = (lin(x, 0.5 * dt, k2x), lin(v, 0.5 * dt, k2v));
            let (k3v, k3x) = (f(x3, v3), v3);
            let (x4, v4) = (lin(x, dt, k3x), lin(v, dt, k3v));
            let (k4v, k4x) = (f(x4, v4), v4);
            tau += dt * (1.0 - dot(v, v)).sqrt();
            let h6 = dt / 6.0;
            for i in 0..3 {
                x[i] += h6 * (k1x[i] + 2.0 * k2x[i] + 2.0 * k3x[i] + k4x[i]);
            }
            for i in 0..3 {
                v[i] += h6 * (k1v[i] + 2.0 * k2v[i] + 2.0 * k3v[i] + k4v[i]);
            }
            t += dt;
            assert!(
                hypot3(x[0], x[1], x[2]) >= R,
                "patch: the ship hits the star"
            );
        }
    } else {
        let ri = hypot2(B, Z0);
        let mut r = ri * sq(1.0 + M / (2.0 * ri));
        let mut phi = libm::atan2(B, Z0);
        let er = [libm::sin(phi), libm::cos(phi)];
        let ep = [libm::cos(phi), -libm::sin(phi)];
        let (vr, vp) = (-V0 * er[1], -V0 * ep[1]);
        let gm = 1.0 / (1.0 - V0 * V0).sqrt();
        let al = (1.0 - 2.0 * M / r).sqrt();
        let e = gm * al;
        let l = r * gm * vp;
        let mut ur = gm * vr * al;
        let (mut t, mut tau, mut next) = (0.0f64, 0.0f64, 0.0f64);
        let dtau = 0.005;
        let fnn = |r: f64, ur: f64| {
            [
                ur,
                -M / (r * r) + l * l / libm::pow(r, 3.0) - 3.0 * M * l * l / libm::pow(r, 4.0),
                l / (r * r),
                e / (1.0 - 2.0 * M / r),
            ]
        };
        let iso = |r: f64| (r - M + (r * r - 2.0 * M * r).sqrt()) / 2.0;
        while t <= TEND + 1.0 {
            if t >= next - 1e-9 {
                let ri2 = iso(r);
                let a = (1.0 - 2.0 * M / r).sqrt();
                let (v_r, v_p) = (ur / e, l * a / (r * e));
                let (s, c) = (libm::sin(phi), libm::cos(phi));
                path.rec(
                    t,
                    ri2 * s,
                    ri2 * c,
                    v_r * s + v_p * c,
                    v_r * c - v_p * s,
                    tau,
                );
                next += 0.25;
            }
            let hd = 0.5 * dtau;
            let k1 = fnn(r, ur);
            let k2 = fnn(r + hd * k1[0], ur + hd * k1[1]);
            let k3 = fnn(r + hd * k2[0], ur + hd * k2[1]);
            let k4 = fnn(r + dtau * k3[0], ur + dtau * k3[1]);
            let d = |i: usize| dtau / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            r += d(0);
            ur += d(1);
            phi += d(2);
            t += d(3);
            tau += dtau;
            let ri2 = iso(r);
            if ri2 < per_r {
                per_r = ri2;
                per_t = t;
            }
            assert!(ri2 >= R, "gr: the ship hits the star");
            assert!(r >= 3.0 * M, "gr: the ship is captured");
        }
    }
    (path, per_r, per_t)
}

struct Ship {
    x: [f64; 3],
    v: [f64; 3],
    tau: f64,
}

fn at(path: &ShipPath, t: f64) -> Ship {
    let i = ((path.t.len() - 2) as f64).min(0f64.max((t / 0.25).floor())) as usize;
    let w = (t - path.t[i]) / (path.t[i + 1] - path.t[i]);
    let l = |a: &[f64]| a[i] + w * (a[i + 1] - a[i]);
    Ship {
        x: [C[0] + l(&path.x), 0.0, C[2] + l(&path.z)],
        v: [l(&path.vx), 0.0, l(&path.vz)],
        tau: l(&path.tau),
    }
}

#[derive(Clone, Copy)]
struct Boost {
    v: f64,
    g: f64,
    vh: [f64; 3],
}

impl Boost {
    fn new(vv: [f64; 3]) -> Boost {
        let v = hypot3(vv[0], vv[1], vv[2]);
        let vh = if v > 0.0 {
            [vv[0] / v, vv[1] / v, vv[2] / v]
        } else {
            [1.0, 0.0, 0.0]
        };
        Boost {
            v,
            g: 1.0 / (1.0 - v * v).sqrt(),
            vh,
        }
    }
    fn to_static(self, kc: [f64; 3]) -> ([f64; 3], f64) {
        let kv = dot(kc, self.vh);
        let k0 = self.g * (1.0 + self.v * kv);
        let mut kk = [0.0; 3];
        for i in 0..3 {
            kk[i] = kc[i] + (self.g - 1.0) * kv * self.vh[i] + self.g * self.v * self.vh[i];
        }
        ([kk[0] / k0, kk[1] / k0, kk[2] / k0], k0)
    }
    fn to_cam(self, k: [f64; 3]) -> [f64; 3] {
        let kv = dot(k, self.vh);
        let k0 = self.g * (1.0 - self.v * kv);
        let mut kk = [0.0; 3];
        for i in 0..3 {
            kk[i] = (k[i] + (self.g - 1.0) * kv * self.vh[i] - self.g * self.v * self.vh[i]) / k0;
        }
        nrm(kk)
    }
}

struct Camera {
    x: [f64; 3],
    v: [f64; 3],
    tau: f64,
    bo: Boost,
    l: [f64; 3],
    f: [f64; 3],
    right: [f64; 3],
    up: [f64; 3],
    d: f64,
}

fn neg(a: [f64; 3]) -> [f64; 3] {
    [-a[0], -a[1], -a[2]]
}

fn camera(path: &ShipPath, t: f64, local: bool) -> Camera {
    let s = at(path, t);
    let sc = sub(C, s.x);
    let nl = if local {
        1.0 + (2.0 * M) / hypot3(sc[0], sc[1], sc[2])
    } else {
        1.0
    };
    let bo = Boost::new([s.v[0] * nl, s.v[1] * nl, s.v[2] * nl]);
    let l = nrm(sc);
    let f = neg(bo.to_cam(neg(l)));
    let right = nrm(cross(f, [0.0, 1.0, 0.0]));
    let up = cross(right, f);
    Camera {
        x: s.x,
        v: s.v,
        tau: s.tau,
        bo,
        l,
        f,
        right,
        up,
        d: hypot3(sc[0], sc[1], sc[2]),
    }
}

/// A beam of the slingshot.
pub struct Beam {
    /// firing time
    pub te: f64,
    /// (multiple of the apparent radius, azimuth degrees)
    pub aim: [f64; 2],
    /// ω_static / ω_laser at the muzzle
    pub ef: f64,
    /// √g₀₀ at the muzzle (GR) or 1
    pub g_emit: f64,
    /// how it ended
    pub end: PathEnd,
    /// how far it turned, degrees
    pub turn: f64,
}

/// The scene shared by all frames: the ship's path, the beams and their points sorted by cell then time.
pub struct Scene {
    /// patch, patch-local or gr
    pub name: String,
    phys: Model,
    local: bool,
    /// the ship's path
    pub path: ShipPath,
    /// periapsis (r, t)
    pub periapsis: (f64, f64),
    /// the lasers
    pub beams: Vec<Beam>,
    lo: [i64; 3],
    gd: [i64; 3],
    start: Vec<i32>,
    occ: Vec<u8>,
    px: Vec<f32>,
    py: Vec<f32>,
    pz: Vec<f32>,
    pt: Vec<f64>,
    pb: Vec<i32>,
    bb: Vec<[f64; 3]>,
    /// seconds spent building it
    pub setup_s: f64,
}

/// One rendered frame.
pub struct Frame {
    /// pixels, `NF` floats each
    pub data: Vec<f32>,
    /// lit points now (x, z) for the map
    pub map: Vec<f32>,
    /// the frame's meta
    pub meta: FrameMeta,
    /// seconds on (rows, pixels)
    pub timing: [f64; 2],
}

/// Per-frame numbers for the meta file.
pub struct FrameMeta {
    /// frame number
    pub fr: usize,
    /// time
    pub t: f64,
    /// ship's proper time
    pub tau: f64,
    /// distance from the centre
    pub d: f64,
    /// speed
    pub v: f64,
    /// surface g factor
    pub g_surf: f64,
    /// sky g factor
    pub g_sky: f64,
    /// disc edge
    pub edge: f64,
    /// aim behind the image, degrees
    pub aim_behind: f64,
    /// range of lit frequency factors
    pub f_lit: Option<(f64, f64)>,
}

fn g00(r: f64) -> f64 {
    let h = M / (2.0 * r);
    sq((1.0 - h) / (1.0 + h))
}

/// JavaScript's `Math.round` (halves up).
fn js_round(x: f64) -> f64 {
    let r = x.floor();
    if x - r >= 0.5 {
        r + 1.0
    } else {
        r
    }
}

fn bb_raw(tk: f64) -> [f64; 3] {
    let gs = |x: f64, mu: f64, s1: f64, s2: f64| {
        libm::exp(-0.5 * sq((x - mu) / (if x < mu { s1 } else { s2 })))
    };
    let xyz = |l: f64| {
        [
            1.056 * gs(l, 599.8, 37.9, 31.0) + 0.362 * gs(l, 442.0, 16.0, 26.7)
                - 0.065 * gs(l, 501.1, 20.4, 26.2),
            0.821 * gs(l, 568.8, 46.9, 40.5) + 0.286 * gs(l, 530.9, 16.3, 31.1),
            1.217 * gs(l, 437.0, 11.8, 36.0) + 0.681 * gs(l, 459.0, 26.0, 13.8),
        ]
    };
    let (mut x, mut y, mut z) = (0.0f64, 0.0f64, 0.0f64);
    let mut l = 380.0;
    while l <= 780.0 {
        let m = l * 1e-9;
        let b = 1.0 / (libm::pow(m, 5.0) * (libm::exp(1.4388e-2 / (m * tk)) - 1.0));
        let c = xyz(l);
        x += b * c[0];
        y += b * c[1];
        z += b * c[2];
        l += 5.0;
    }
    [
        0f64.max((3.2406 * x - 1.5372 * y - 0.4986 * z) / y),
        0f64.max((-0.9689 * x + 1.8758 * y + 0.0415 * z) / y),
        0f64.max((0.0557 * x - 0.2040 * y + 1.0570 * z) / y),
    ]
}

const T0: f64 = 6500.0;
const NT: usize = 1200;

impl Scene {
    /// Fly the ship, fire and trace every beam (in parallel), and sort their points.
    pub fn build(name: &str) -> Scene {
        let t0 = std::time::Instant::now();
        let gr = name == "gr";
        let local = name == "patch-local";
        let phys = if gr { Model::Gr } else { Model::Patch };
        let ix = Index::new(phys, M);
        let (path, per_r, per_t) = ship_path(gr);
        let aims: [[f64; 2]; 7] = [
            [0.0, 0.0],
            [1.1, 0.0],
            [1.4, 0.0],
            [1.1, 180.0],
            [1.4, 180.0],
            [1.15, 90.0],
            [1.15, 270.0],
        ];
        let pi = core::f64::consts::PI;
        let mut fires = Vec::new();
        let mut te = 0.0;
        while te <= TEND - 20.0 {
            fires.push(te);
            te += FIRE;
        }
        let body = Body {
            at: C,
            rg: M,
            radius: R,
            model: phys,
        };
        // each firing: its beams and their points, in order
        type Out = (Vec<Beam>, Vec<(f64, f64, f64, f64, u32)>);
        let per: Vec<Out> = fires
            .par_iter()
            .map(|&te| {
                let cam = camera(&path, te, local);
                let edge = disc_edge(cam.d, R, &ix, 4.0 * cam.d, 0.05);
                let e1 = nrm(cross(cam.l, [0.0, 1.0, 0.0]));
                let e2 = cross(e1, cam.l);
                let src: [f64; 3] = core::array::from_fn(|i| {
                    cam.x[i] + 1.5 * cam.right[i] - 1.0 * cam.up[i] + 0.5 * cam.f[i]
                });
                let mut beams = Vec::new();
                let mut pts = Vec::new();
                for (ai, &[k, az]) in aims.iter().enumerate() {
                    let mut kc = cam.f;
                    if k > 0.0 {
                        let zr = (az * pi) / 180.0;
                        let mut ax = [0.0; 3];
                        let mut es = [0.0; 3];
                        for i in 0..3 {
                            ax[i] = libm::cos(zr) * e1[i] + libm::sin(zr) * e2[i];
                        }
                        for i in 0..3 {
                            es[i] = libm::cos(edge) * cam.l[i] + libm::sin(edge) * ax[i];
                        }
                        let ec = neg(cam.bo.to_cam(neg(es)));
                        let ang = libm::acos(dot(ec, cam.f).min(1.0));
                        let ef = dot(ec, cam.f);
                        let pe = nrm(sub(ec, [cam.f[0] * ef, cam.f[1] * ef, cam.f[2] * ef]));
                        let a = k * ang;
                        let mut kk = [0.0; 3];
                        for i in 0..3 {
                            kk[i] = libm::cos(a) * cam.f[i] + libm::sin(a) * pe[i];
                        }
                        kc = nrm(kk);
                    }
                    let (sk, sf) = cam.bo.to_static(kc);
                    let p = null_path(src, sk, te, &body, te + TMAX, 0.002, 600000);
                    let sr = sub(src, C);
                    let re = hypot3(sr[0], sr[1], sr[2]);
                    let bi = ai as u32; // index within the firing; offset added below
                    beams.push(Beam {
                        te,
                        aim: [k, az],
                        ef: sf,
                        g_emit: if gr { g00(re).sqrt() } else { 1.0 },
                        end: p.end,
                        turn: libm::acos(dot(sk, p.k_end).clamp(-1.0, 1.0)) * 180.0 / pi,
                    });
                    let mut prev: Option<[f64; 4]> = None;
                    for i in 0..p.n() {
                        let tt = p.t[i];
                        if tt - te < MUZZLE {
                            continue;
                        }
                        let q = [p.x[3 * i], p.x[3 * i + 1], p.x[3 * i + 2], tt];
                        if hypot3(q[0] - C[0], q[1] - C[1], q[2] - C[2]) > CLIP {
                            break;
                        }
                        if let Some(pv) = prev {
                            let dd = hypot3(q[0] - pv[0], q[1] - pv[1], q[2] - pv[2]);
                            let m = (dd / SPACING).ceil() as i64;
                            for j in 1..m {
                                let u = j as f64 / m as f64;
                                pts.push((
                                    pv[0] + u * (q[0] - pv[0]),
                                    pv[1] + u * (q[1] - pv[1]),
                                    pv[2] + u * (q[2] - pv[2]),
                                    pv[3] + u * (tt - pv[3]),
                                    bi,
                                ));
                            }
                        }
                        pts.push((q[0], q[1], q[2], tt, bi));
                        prev = Some(q);
                    }
                }
                (beams, pts)
            })
            .collect();
        let mut beams = Vec::new();
        let mut pts: Vec<(f64, f64, f64, f64, u32)> = Vec::new();
        for (bs, ps) in per {
            let off = beams.len() as u32;
            beams.extend(bs);
            pts.extend(ps.into_iter().map(|(x, y, z, t, b)| (x, y, z, t, b + off)));
        }
        // the dense grid
        let cf = |x: f64| (x / CELL).floor() as i64;
        let (mut lo, mut hi) = ([1_000_000_000i64; 3], [-1_000_000_000i64; 3]);
        for p in &pts {
            let c = [cf(p.0), cf(p.1), cf(p.2)];
            for k in 0..3 {
                lo[k] = lo[k].min(c[k]);
                hi[k] = hi[k].max(c[k]);
            }
        }
        for k in 0..3 {
            lo[k] -= 1;
            hi[k] += 1;
        }
        let gd = [hi[0] - lo[0] + 1, hi[1] - lo[1] + 1, hi[2] - lo[2] + 1];
        let nc = (gd[0] * gd[1] * gd[2]) as usize;
        let np = pts.len();
        let cell_of = |p: &(f64, f64, f64, f64, u32)| {
            (((cf(p.0) - lo[0]) * gd[1] + (cf(p.1) - lo[1])) * gd[2] + (cf(p.2) - lo[2])) as usize
        };
        let mut start = vec![0i32; nc + 1];
        let pc: Vec<usize> = pts.iter().map(cell_of).collect();
        for &c in &pc {
            start[c + 1] += 1;
        }
        for c in 0..nc {
            start[c + 1] += start[c];
        }
        let mut fill: Vec<i32> = start[..nc].to_vec();
        let mut order = vec![0u32; np];
        for (p, &c) in pc.iter().enumerate() {
            order[fill[c] as usize] = p as u32;
            fill[c] += 1;
        }
        // sort each cell by time (stable, as Array.prototype.sort)
        {
            let mut chunks: Vec<&mut [u32]> = Vec::with_capacity(nc);
            let mut rest: &mut [u32] = &mut order;
            for c in 0..nc {
                let len = (start[c + 1] - start[c]) as usize;
                let (a, b) = rest.split_at_mut(len);
                if len > 1 {
                    chunks.push(a);
                }
                rest = b;
            }
            chunks.par_iter_mut().for_each(|sl| {
                sl.sort_by(|&u, &v| pts[u as usize].3.partial_cmp(&pts[v as usize].3).unwrap())
            });
        }
        let px = order.iter().map(|&p| pts[p as usize].0 as f32).collect();
        let py = order.iter().map(|&p| pts[p as usize].1 as f32).collect();
        let pz = order.iter().map(|&p| pts[p as usize].2 as f32).collect();
        let pt = order.iter().map(|&p| pts[p as usize].3).collect();
        let pb = order.iter().map(|&p| pts[p as usize].4 as i32).collect();
        let mut occ = vec![0u8; nc];
        for cx in 1..gd[0] - 1 {
            for cy in 1..gd[1] - 1 {
                for cz in 1..gd[2] - 1 {
                    let c = ((cx * gd[1] + cy) * gd[2] + cz) as usize;
                    if start[c + 1] == start[c] {
                        continue;
                    }
                    for a in -1..=1 {
                        for b in -1..=1 {
                            for d in -1..=1 {
                                occ[(((cx + a) * gd[1] + cy + b) * gd[2] + cz + d) as usize] = 1;
                            }
                        }
                    }
                }
            }
        }
        // the black-body colours
        let w0 = bb_raw(T0);
        let (lt0, lt1) = (libm::log(800.0), libm::log(80000.0));
        let bb = (0..NT)
            .into_par_iter()
            .map(|i| {
                let c = bb_raw(libm::exp(
                    lt0 + ((lt1 - lt0) * i as f64) / (NT as f64 - 1.0),
                ));
                [c[0] / w0[0], c[1] / w0[1], c[2] / w0[2]]
            })
            .collect();
        eprintln!(
            "{name} beams {} points {} grid {} {} {}",
            beams.len(),
            np,
            gd[0],
            gd[1],
            gd[2]
        );
        Scene {
            name: name.to_string(),
            phys,
            local,
            path,
            periapsis: (per_r, per_t),
            beams,
            lo,
            gd,
            start,
            occ,
            px,
            py,
            pz,
            pt,
            pb,
            bb,
            setup_s: t0.elapsed().as_secs_f64(),
        }
    }

    fn bb(&self, tk: f64) -> [f64; 3] {
        let (lt0, lt1) = (libm::log(800.0), libm::log(80000.0));
        let i = js_round(((libm::log(tk) - lt0) / (lt1 - lt0)) * (NT as f64 - 1.0))
            .min(NT as f64 - 1.0)
            .max(0.0);
        self.bb[i as usize]
    }

    /// Render frame `fr` at `w × h`.
    pub fn frame(&self, fr: usize, w: usize, h: usize, sky_mode: Far) -> Frame {
        let t0 = std::time::Instant::now();
        let gr = self.phys == Model::Gr;
        let ix = Index::new(self.phys, M);
        let tnow = fr as f64 * DT_FR;
        let cam = camera(&self.path, tnow, self.local);
        let (d, e, l) = (cam.d, cam.x, cam.l);
        let e1 = nrm(cross(l, [0.0, 1.0, 0.0]));
        let e2 = cross(e1, l);
        let thmax = core::f64::consts::PI - 1e-3;
        let tab = RayTable::build(&Spec {
            d,
            radius: R,
            ix,
            step: 0.25,
            far: 280.0,
            hit_rows: 400,
            out_rows: 1500,
            thmax,
            frac: 0.02,
            c: 1.0,
            sky: sky_mode,
        });
        let t1 = t0.elapsed().as_secs_f64();
        let g_ratio = if gr { 1.0 / g00(d).sqrt() } else { 1.0 };
        let fl = 1.0 / libm::tan((FOV * core::f64::consts::PI) / 360.0);
        let nn = tab.nn;
        let gd = self.gd;
        let lo = self.lo;
        let mut data = vec![0f32; w * h * NF];
        let stats: Vec<(f64, f64, usize)> = data
            .par_chunks_mut(w * NF)
            .enumerate()
            .map_init(
                || (vec![-1.0f64; self.beams.len()], Vec::<usize>::new()),
                |(fb, found), (py, row)| {
                    let (mut lf_min, mut lf_max, mut n_lit) = (1e9f64, -1e9f64, 0usize);
                    for px in 0..w {
                        let u =
                            ((2.0 * (px as f64 + 0.5)) / w as f64 - 1.0) * (w as f64 / h as f64);
                        let vv = 1.0 - (2.0 * (py as f64 + 0.5)) / h as f64;
                        let dc: [f64; 3] = core::array::from_fn(|i| {
                            fl * cam.f[i] + u * cam.right[i] + vv * cam.up[i]
                        });
                        let dc = nrm(dc);
                        let (sk, sf) = cam.bo.to_static(neg(dc));
                        let dr = neg(sk);
                        let kfac = 1.0 / sf;
                        let th = thmax.min(libm::acos(dot(dr, l).clamp(-1.0, 1.0)));
                        let (q1, q2) = (dot(dr, e1), dot(dr, e2));
                        let mut ql = hypot2(q1, q2);
                        if ql == 0.0 || ql.is_nan() {
                            ql = 1.0;
                        }
                        let (c1, c2) = (q1 / ql, q2 / ql);
                        let pd = [
                            c1 * e1[0] + c2 * e2[0],
                            c1 * e1[1] + c2 * e2[1],
                            c1 * e1[2] + c2 * e2[2],
                        ];
                        let (rlo, rhi, wv, hit) = tab.locate(th);
                        let (i0, i1) = (rlo * nn, rhi * nn);
                        let ne = tab.n_end[rlo].min(tab.n_end[rhi]).max(0) as usize;
                        let o = px * NF;
                        found.clear();
                        for j in 0..ne {
                            let a = tab.a[i0 + j] as f64
                                + wv * (tab.a[i1 + j] as f64 - tab.a[i0 + j] as f64);
                            let p = tab.p[i0 + j] as f64
                                + wv * (tab.p[i1 + j] as f64 - tab.p[i0 + j] as f64);
                            let x = e[0] + a * l[0] + p * pd[0];
                            let y = e[1] + a * l[1] + p * pd[1];
                            let z = e[2] + a * l[2] + p * pd[2];
                            let cx = (x / CELL).floor() as i64 - lo[0];
                            let cy = (y / CELL).floor() as i64 - lo[1];
                            let cz = (z / CELL).floor() as i64 - lo[2];
                            if cx < 1
                                || cx >= gd[0] - 1
                                || cy < 1
                                || cy >= gd[1] - 1
                                || cz < 1
                                || cz >= gd[2] - 1
                            {
                                continue;
                            }
                            if self.occ[((cx * gd[1] + cy) * gd[2] + cz) as usize] == 0 {
                                continue;
                            }
                            let tb = tab.t[i0 + j] as f64
                                + wv * (tab.t[i1 + j] as f64 - tab.t[i0 + j] as f64);
                            let te = tnow - tb;
                            let tlo = te - PULSE;
                            let rout = CELL.min(0.15f64.max(0.006 * tb));
                            let r2 = rout * rout;
                            for da in -1..=1 {
                                for db in -1..=1 {
                                    for dd in -1..=1 {
                                        let c = (((cx + da) * gd[1] + cy + db) * gd[2] + cz + dd)
                                            as usize;
                                        let (s, en) =
                                            (self.start[c] as usize, self.start[c + 1] as usize);
                                        if s == en {
                                            continue;
                                        }
                                        let (mut l2, mut h2) = (s, en);
                                        while l2 < h2 {
                                            let m = (l2 + h2) >> 1;
                                            if self.pt[m] < tlo {
                                                l2 = m + 1;
                                            } else {
                                                h2 = m;
                                            }
                                        }
                                        let mut k = l2;
                                        while k < en && self.pt[k] <= te {
                                            let dx = self.px[k] as f64 - x;
                                            let dy = self.py[k] as f64 - y;
                                            let dz = self.pz[k] as f64 - z;
                                            let d2 = dx * dx + dy * dy + dz * dz;
                                            k += 1;
                                            if d2 > r2 {
                                                continue;
                                            }
                                            let bi = self.pb[k - 1] as usize;
                                            let wgt = 1f64.min((rout - d2.sqrt()) / (0.3 * rout));
                                            if fb[bi] < 0.0 {
                                                fb[bi] = wgt;
                                                found.push(bi);
                                            } else if wgt > fb[bi] {
                                                fb[bi] = wgt;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        let (mut lr, mut lg, mut lb) = (0.0f64, 0.0f64, 0.0f64);
                        for &bi in found.iter() {
                            let b = &self.beams[bi];
                            let f = kfac * b.ef * b.g_emit * g_ratio;
                            let rgb = self.bb(T0 * f);
                            let i = 0.7 * fb[bi] * f;
                            lr += i * rgb[0];
                            lg += i * rgb[1];
                            lb += i * rgb[2];
                            fb[bi] = -1.0;
                            if f < lf_min {
                                lf_min = f;
                            }
                            if f > lf_max {
                                lf_max = f;
                            }
                            n_lit += 1;
                        }
                        row[o] = hit as u8 as f32;
                        row[o + 4] = kfac as f32;
                        row[o + 5] = lr as f32;
                        row[o + 6] = lg as f32;
                        row[o + 7] = lb as f32;
                        if !hit {
                            let (a, p) = tab.far_dir(rlo, rhi, wv, th);
                            let kd = nrm([
                                a * l[0] + p * pd[0],
                                a * l[1] + p * pd[1],
                                a * l[2] + p * pd[2],
                            ]);
                            row[o + 1] = kd[0] as f32;
                            row[o + 2] = kd[1] as f32;
                            row[o + 3] = kd[2] as f32;
                        } else {
                            row[o + 1] = 0.0;
                            row[o + 2] = 0.0;
                            row[o + 3] = 0.0;
                        }
                    }
                    (lf_min, lf_max, n_lit)
                },
            )
            .collect();
        let (mut lf_min, mut lf_max, mut n_lit) = (1e9f64, -1e9f64, 0usize);
        for (a, b, n) in stats {
            lf_min = lf_min.min(a);
            lf_max = lf_max.max(b);
            n_lit += n;
        }
        let mut map = Vec::new();
        let mut k = 0;
        while k < self.pt.len() {
            if self.pt[k] <= tnow && self.pt[k] >= tnow - PULSE {
                map.push(self.px[k]);
                map.push(self.pz[k]);
            }
            k += 6;
        }
        let v = hypot3(cam.v[0], cam.v[1], cam.v[2]);
        let meta = FrameMeta {
            fr,
            t: tnow,
            tau: cam.tau,
            d,
            v,
            g_surf: if gr { (g00(R) / g00(d)).sqrt() } else { 1.0 },
            g_sky: g_ratio,
            edge: tab.edge,
            aim_behind: libm::acos(dot(cam.bo.to_cam(l), cam.f).min(1.0)) * 180.0
                / core::f64::consts::PI,
            f_lit: if n_lit > 0 {
                Some((lf_min, lf_max))
            } else {
                None
            },
        };
        Frame {
            data,
            map,
            meta,
            timing: [t1, t0.elapsed().as_secs_f64() - t1],
        }
    }
}

/// Number of frames in the shot.
pub const FRAMES: usize = NFR;

#[cfg(test)]
mod tests {
    //! The slingshot's redshift channels against SRKit and the areal-radius form: `kfac` is the special-relativistic
    //! Doppler factor between the camera and the local static observer, and `1/√g00` the static observer's
    //! gravitational shift of the sky. Test-only, so the frame output stays byte-identical to Node.
    use super::*;
    use srkit_core::kinematics::{aberrate, doppler_factor};
    use srkit_core::Vec3;

    #[test]
    fn boost_matches_srkit() {
        let mut s = 7u64;
        let mut rnd = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut worst = 0f64;
        for _ in 0..2000 {
            let sp = 0.95 * rnd();
            let v = nrm([2.0 * rnd() - 1.0, 2.0 * rnd() - 1.0, 2.0 * rnd() - 1.0]);
            let v = [sp * v[0], sp * v[1], sp * v[2]];
            let n = nrm([2.0 * rnd() - 1.0, 2.0 * rnd() - 1.0, 2.0 * rnd() - 1.0]);
            let (k_static, k0) = Boost::new(v).to_static(n);
            let vm = Vec3::new(-v[0], -v[1], -v[2]);
            let d =
                doppler_factor(vm, Vec3::new(0.0, 0.0, 0.0), Vec3::new(n[0], n[1], n[2])).unwrap();
            let a = aberrate(Vec3::new(n[0], n[1], n[2]), vm).unwrap();
            worst = worst.max((1.0 / k0 - d).abs() / d);
            worst = worst.max(
                (k_static[0] - a.x).abs() + (k_static[1] - a.y).abs() + (k_static[2] - a.z).abs(),
            );
        }
        assert!(worst < 1e-13, "{worst}");
    }

    #[test]
    fn isotropic_static_shift_is_areal() {
        for &rho in &[1.6f64, 2.0, 5.0, 30.0, 1e4] {
            let h = M / (2.0 * rho);
            let r_areal = rho * (1.0 + h) * (1.0 + h);
            let want = 1.0 / (1.0 - 2.0 * M / r_areal).sqrt();
            let got = 1.0 / g00(rho).sqrt();
            // near the horizon `1 − 2M/r` cancels, so the reference itself loses digits
            assert!((got - want).abs() < 1e-11 * want, "{rho}: {got} {want}");
        }
    }
}
