//! `tools/lensorbit-render.mjs`: the view from a camera on a circular orbit (40 m) round the body (r_g 3 m, R 8 m)
//! with 25 white lasers fixed to the camera. The orbit is circular, so in the frame turning with the camera the
//! lasers are steady "sprinkler" curves and one render serves every frame (the compose step turns the sky).
//! Output per pixel (Float32): `[hit, sky dir xyz, kfac]` then 6 × `(beam, tau, T, coverage)`.

use crate::grid::Grid;
use crate::js::{cross, dot, hypot2, hypot3, nrm, sq};
use crate::optics::{null_path, Body, Index, Model, PathEnd};
use crate::table::{Far, RayTable, Spec};
use rayon::prelude::*;

/// Crossings stored per pixel.
pub const K: usize = 6;
/// Floats per pixel.
pub const NF: usize = 5 + 4 * K;

/// One laser of the orbit shot.
pub struct Beam {
    /// (angle from the aim, azimuth) in degrees
    pub aim: [f64; 2],
    /// ω_static / ω_emitted at the muzzle
    pub ef: f64,
    /// how it ended
    pub end: PathEnd,
    /// how far it turned, degrees
    pub turn: f64,
    /// the t = 0 beam's nodes, every 0.4 light-m (x, y, z, t), for the map
    pub path: Vec<[f64; 4]>,
}

/// A finished orbit render (rows `y0..y1`).
pub struct OrbitFrame {
    /// pixels, `NF` floats each
    pub data: Vec<f32>,
    /// the lasers
    pub beams: Vec<Beam>,
    /// the camera's speed seen by the static observer (c = 1)
    pub v: f64,
    /// its Lorentz factor
    pub gamma: f64,
    /// orbital angular speed, rad per light-metre
    pub omega: f64,
    /// Schwarzschild r of the orbit (= D in the patch)
    pub r_s: f64,
    /// the disc's edge, rad
    pub edge: f64,
    /// eye's distance (isotropic)
    pub d: f64,
    /// angle between the aim and the star's image, degrees
    pub aim_behind: f64,
    /// g factors for the compose step
    pub g_surf: f64,
    /// sky's g factor
    pub g_sky: f64,
    /// proper time per coordinate time on the orbit
    pub clock: f64,
    /// seconds on (beams, rows, pixels)
    pub timing: [f64; 3],
}

#[derive(Clone, Copy)]
struct Boost {
    v: f64,
    g: f64,
    vh: [f64; 3],
}

impl Boost {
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

/// Render the orbit shot for `model`, rows `y0..y1` of `w × h`.
pub fn render(model: Model, w: usize, h: usize, y0: usize, y1: usize, sky_mode: Far) -> OrbitFrame {
    let t0 = std::time::Instant::now();
    let pi = core::f64::consts::PI;
    let (rg, radius, c_at, e, fov) = (3.0, 8.0, [0.0, 0.0, -40.0], [0.0, 0.0, 0.0], 100.0);
    let gr = model == Model::Gr;
    let ix = Index::new(model, rg);
    let s = [c_at[0] - e[0], c_at[1] - e[1], c_at[2] - e[2]];
    let d = hypot3(s[0], s[1], s[2]);
    let l = nrm(s);
    let r_s = if gr { d * sq(1.0 + rg / (2.0 * d)) } else { d };
    let v = if gr {
        (rg / (r_s - 2.0 * rg)).sqrt()
    } else {
        ((rg / d) * (1.0 - (4.0 * rg) / d) / (1.0 - rg / d)).sqrt()
    };
    let om = if gr {
        (rg / libm::pow(r_s, 3.0)).sqrt()
    } else {
        v / d
    };
    let gam = 1.0 / (1.0 - v * v).sqrt();
    let bo = Boost {
        v,
        g: gam,
        vh: [1.0, 0.0, 0.0],
    };
    let neg = |a: [f64; 3]| [-a[0], -a[1], -a[2]];
    let c_star = neg(bo.to_cam(neg(l)));
    let f_ = c_star;
    let right = nrm(cross(f_, [0.0, 1.0, 0.0]));
    let up = cross(right, f_);
    let e1 = nrm(cross(l, [0.0, 1.0, 0.0]));
    let e2 = cross(e1, l);
    let rot = |p: [f64; 3], a: f64| {
        let (ca, sa) = (libm::cos(a), libm::sin(a));
        let (x, z) = (p[0] - c_at[0], p[2] - c_at[2]);
        [c_at[0] + x * ca + z * sa, p[1], c_at[2] - x * sa + z * ca]
    };
    // 1. the beams
    let lc = bo.to_cam(l);
    let lr = nrm(cross(lc, [0.0, 1.0, 0.0]));
    let lu = cross(lr, lc);
    let mut src = [0.0; 3];
    for i in 0..3 {
        src[i] = e[i] + 1.5 * right[i] - 1.0 * up[i] + 0.5 * f_[i];
    }
    let mut aims: Vec<[f64; 2]> = vec![[0.0, 0.0]];
    for a in [17.0, 19.0, 20.0, 21.0, 22.0, 24.0] {
        for az in [0.0, 90.0, 180.0, 270.0] {
            let extra = if a == 19.0 || a == 21.0 || a == 24.0 {
                45.0
            } else {
                0.0
            };
            aims.push([a, az + extra]);
        }
    }
    let (tmax, muzzle, spacing) = (260.0, 22.0, 0.06);
    let body = Body {
        at: c_at,
        rg,
        radius,
        model,
    };
    let traced: Vec<_> = aims
        .par_iter()
        .map(|&[a, az]| {
            let (ar, zr) = ((a * pi) / 180.0, (az * pi) / 180.0);
            let mut kc = [0.0; 3];
            for i in 0..3 {
                kc[i] = libm::cos(ar) * lc[i]
                    + libm::sin(ar) * (libm::cos(zr) * lr[i] + libm::sin(zr) * lu[i]);
            }
            let (sk, sf) = bo.to_static(nrm(kc));
            let p = null_path(src, sk, 0.0, &body, tmax, 0.002, 600000);
            let turn = libm::acos(dot(sk, p.k_end).clamp(-1.0, 1.0)) * 180.0 / pi;
            (p, sf, turn)
        })
        .collect();
    // the sprinkler curves in the turning frame, resampled to `spacing`
    const CELL: f64 = 0.5;
    let mut pts: Vec<(u32, [f64; 3], f64)> = Vec::new();
    for (bi, (b, _, _)) in traced.iter().enumerate() {
        let mut prev: Option<[f64; 4]> = None;
        for i in 0..b.n() {
            let t = b.t[i];
            if t < muzzle {
                continue;
            }
            let q = rot([b.x[3 * i], b.x[3 * i + 1], b.x[3 * i + 2]], -om * t);
            if let Some(pv) = prev {
                let dd = hypot3(q[0] - pv[0], q[1] - pv[1], q[2] - pv[2]);
                let m = (dd / spacing).ceil() as i64;
                for j in 1..m {
                    let u = j as f64 / m as f64;
                    pts.push((
                        bi as u32,
                        [
                            pv[0] + u * (q[0] - pv[0]),
                            pv[1] + u * (q[1] - pv[1]),
                            pv[2] + u * (q[2] - pv[2]),
                        ],
                        pv[3] + u * (t - pv[3]),
                    ));
                }
            }
            pts.push((bi as u32, q, t));
            prev = Some([q[0], q[1], q[2], t]);
        }
    }
    let cell_of = |x: f64| (x / CELL).floor() as i64;
    let grid = Grid::build(&pts, |p| {
        [cell_of(p.1[0]), cell_of(p.1[1]), cell_of(p.1[2])]
    });
    let (mut b0, mut b1) = ([i64::MAX; 3], [i64::MIN; 3]);
    for p in &pts {
        for k in 0..3 {
            let c = cell_of(p.1[k]);
            b0[k] = b0[k].min(c);
            b1[k] = b1[k].max(c);
        }
    }
    for k in 0..3 {
        b0[k] -= 1;
        b1[k] += 1;
    }
    let gdim = [b1[0] - b0[0] + 1, b1[1] - b0[1] + 1, b1[2] - b0[2] + 1];
    let mut occ = vec![0u8; (gdim[0] * gdim[1] * gdim[2]) as usize];
    for p in &pts {
        let c = [cell_of(p.1[0]), cell_of(p.1[1]), cell_of(p.1[2])];
        for a in -1..=1 {
            for b in -1..=1 {
                for dd in -1..=1 {
                    occ[(((c[0] + a - b0[0]) * gdim[1] + (c[1] + b - b0[1])) * gdim[2]
                        + (c[2] + dd - b0[2])) as usize] = 1;
                }
            }
        }
    }
    let t1 = t0.elapsed().as_secs_f64();
    // 2. the rows (static frame), light time in light-metres
    let tab = RayTable::build(&Spec {
        d,
        radius,
        ix,
        step: 0.1,
        far: 170.0,
        hit_rows: 1200,
        out_rows: 7000,
        thmax: 2.7,
        frac: 0.02,
        c: 1.0,
        sky: sky_mode,
    });
    let t2 = t0.elapsed().as_secs_f64();
    // 3. every pixel
    let fl = 1.0 / libm::tan((fov * pi) / 360.0);
    let (rin, rout, search) = (0.22, 0.32, 0.35);
    let nn = tab.nn;
    let mut data = vec![0f32; w * (y1 - y0) * NF];
    data.par_chunks_mut(w * NF)
        .enumerate()
        .for_each(|(ry, row)| {
            let py = y0 + ry;
            let mut best: Vec<(u32, f64, f64, f64)> = Vec::with_capacity(16);
            for px in 0..w {
                let u = ((2.0 * (px as f64 + 0.5)) / w as f64 - 1.0) * (w as f64 / h as f64);
                let vv = 1.0 - (2.0 * (py as f64 + 0.5)) / h as f64;
                let mut dc = [0.0; 3];
                for i in 0..3 {
                    dc[i] = fl * f_[i] + u * right[i] + vv * up[i];
                }
                let dc = nrm(dc);
                let (sk, sf) = bo.to_static(neg(dc));
                let dir = neg(sk);
                let kfac = 1.0 / sf;
                let th = libm::acos(dot(dir, l).clamp(-1.0, 1.0));
                let (q1, q2) = (dot(dir, e1), dot(dir, e2));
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
                let (lo, hi, wv, hit) = tab.locate(th);
                let (i0, i1) = (lo * nn, hi * nn);
                let ne = tab.n_end[lo].min(tab.n_end[hi]).max(0) as usize;
                let o = px * NF;
                best.clear();
                for j in 0..ne {
                    let a =
                        tab.a[i0 + j] as f64 + wv * (tab.a[i1 + j] as f64 - tab.a[i0 + j] as f64);
                    let p =
                        tab.p[i0 + j] as f64 + wv * (tab.p[i1 + j] as f64 - tab.p[i0 + j] as f64);
                    let tb =
                        tab.t[i0 + j] as f64 + wv * (tab.t[i1 + j] as f64 - tab.t[i0 + j] as f64);
                    let [x, y, z] = rot(
                        [
                            e[0] + a * l[0] + p * pd[0],
                            e[1] + a * l[1] + p * pd[1],
                            e[2] + a * l[2] + p * pd[2],
                        ],
                        om * tb,
                    );
                    let (cx, cy, cz) = (cell_of(x), cell_of(y), cell_of(z));
                    if cx < b0[0]
                        || cx > b1[0]
                        || cy < b0[1]
                        || cy > b1[1]
                        || cz < b0[2]
                        || cz > b1[2]
                    {
                        continue;
                    }
                    if occ[(((cx - b0[0]) * gdim[1] + (cy - b0[1])) * gdim[2] + (cz - b0[2]))
                        as usize]
                        == 0
                    {
                        continue;
                    }
                    for da in -1..=1 {
                        for db in -1..=1 {
                            for dd in -1..=1 {
                                for &(bi, q, bt) in grid.cell(cx + da, cy + db, cz + dd) {
                                    let (dx, dy, dz) = (q[0] - x, q[1] - y, q[2] - z);
                                    let d2 = dx * dx + dy * dy + dz * dz;
                                    if d2 > search * search {
                                        continue;
                                    }
                                    match best.iter_mut().find(|r| r.0 == bi) {
                                        Some(r) => {
                                            if d2 < r.1 {
                                                *r = (bi, d2, bt, tb);
                                            }
                                        }
                                        None => best.push((bi, d2, bt, tb)),
                                    }
                                }
                            }
                        }
                    }
                }
                let mut n = 0;
                for &(bi, d2, tau, tk) in &best {
                    let wgt = ((rout - d2.sqrt()) / (rout - rin)).clamp(0.0, 1.0);
                    if wgt <= 0.0 || n >= K {
                        continue;
                    }
                    row[o + 5 + 4 * n] = bi as f32;
                    row[o + 6 + 4 * n] = tau as f32;
                    row[o + 7 + 4 * n] = tk as f32;
                    row[o + 8 + 4 * n] = wgt as f32;
                    n += 1;
                }
                while n < K {
                    row[o + 8 + 4 * n] = 0.0;
                    n += 1;
                }
                row[o] = hit as u8 as f32;
                row[o + 4] = kfac as f32;
                if !hit {
                    let (a, p) = tab.far_dir(lo, hi, wv, th);
                    let kd = nrm([
                        a * l[0] + p * pd[0],
                        a * l[1] + p * pd[1],
                        a * l[2] + p * pd[2],
                    ]);
                    row[o + 1] = kd[0] as f32;
                    row[o + 2] = kd[1] as f32;
                    row[o + 3] = kd[2] as f32;
                }
            }
        });
    let t3 = t0.elapsed().as_secs_f64();
    let g00 = |r: f64| {
        let hh = rg / (2.0 * r);
        sq((1.0 - hh) / (1.0 + hh))
    };
    let beams = traced
        .iter()
        .enumerate()
        .map(|(i, (p, sf, turn))| {
            let mut path = Vec::new();
            let mut lt = -1.0;
            for j in 0..p.n() {
                if p.t[j] - lt >= 0.4 || j == p.n() - 1 {
                    lt = p.t[j];
                    path.push([p.x[3 * j], p.x[3 * j + 1], p.x[3 * j + 2], lt]);
                }
            }
            Beam {
                aim: aims[i],
                ef: *sf,
                end: p.end,
                turn: *turn,
                path,
            }
        })
        .collect();
    OrbitFrame {
        data,
        beams,
        v,
        gamma: gam,
        omega: om,
        r_s,
        edge: tab.edge,
        d,
        aim_behind: libm::acos(dot(lc, f_)) * 180.0 / pi,
        g_surf: if gr {
            (g00(radius) / g00(d)).sqrt()
        } else {
            1.0
        },
        g_sky: if gr { 1.0 / g00(d).sqrt() } else { 1.0 },
        clock: if gr {
            (1.0 - (3.0 * rg) / r_s).sqrt()
        } else {
            1.0 / gam
        },
        timing: [t1, t2 - t1, t3 - t2],
    }
}
