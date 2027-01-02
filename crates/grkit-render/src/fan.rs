//! `tools/lensfan-render.mjs`: the first-person view of the ?lensFan shot, one bent ray per pixel from a static
//! eye, eleven laser beams fired past the body in the plane y = 0. Output per pixel (Float32): sky rgb (or −1 if the
//! ray ends on the body) and up to 4 crossings `(beam, front time s, light time back s, coverage)`.

use crate::grid::Grid;
use crate::js::{cross, hypot2, hypot3, nrm, sq, Lcg};
use crate::optics::{null_path, Body, Index, Model, PathEnd};
use crate::table::{Far, RayTable, Spec};
use rayon::prelude::*;
use std::collections::HashMap;

/// Crossings stored per pixel.
pub const K: usize = 4;
/// Floats per pixel.
pub const NF: usize = 3 + 4 * K;

/// The sky: random stars and a faint band, as the Node renderer builds it (same generator, same seed).
pub struct Sky {
    stars: HashMap<i64, Vec<([f64; 3], f64, f64)>>,
    band: [f64; 3],
}

const SB: f64 = 2.0 * core::f64::consts::PI / 180.0;
const SR: f64 = (0.09 * core::f64::consts::PI) / 180.0;

#[inline]
fn key(i: i64, k: i64) -> i64 {
    i * 100003 + k
}

impl Sky {
    /// 9000 stars from the seed 12345.
    pub fn new() -> Sky {
        let mut g = Lcg(12345);
        let mut stars: HashMap<i64, Vec<([f64; 3], f64, f64)>> = HashMap::new();
        let pi = core::f64::consts::PI;
        for _ in 0..9000 {
            let zz = 2.0 * g.rand() - 1.0;
            let ph = 2.0 * pi * g.rand();
            let rr = (1.0 - zz * zz).sqrt();
            let v = [rr * libm::cos(ph), rr * libm::sin(ph), zz];
            let mag = libm::pow(g.rand(), 6.0);
            let tint = g.rand();
            let lat = libm::asin(v[2]);
            let lon = libm::atan2(v[1], v[0]);
            let kk = key((lat / SB).floor() as i64, (lon / SB).floor() as i64);
            stars
                .entry(kk)
                .or_default()
                .push((v, 0.15 + 0.85 * mag, tint));
        }
        Sky {
            stars,
            band: nrm([0.3, 0.9, 0.35]),
        }
    }

    /// The colour seen along the unit direction `v`.
    pub fn colour(&self, v: [f64; 3]) -> [f64; 3] {
        let lat = libm::asin(v[2].clamp(-1.0, 1.0));
        let lon = libm::atan2(v[1], v[0]);
        let li = (lat / SB).floor() as i64;
        let lo = (lon / SB).floor() as i64;
        let (mut r, mut g, mut b) = (0.0f64, 0.0f64, 0.0f64);
        let bd =
            libm::asin((v[0] * self.band[0] + v[1] * self.band[1] + v[2] * self.band[2]).abs());
        let band = 0.05 * libm::exp(-sq(bd / 0.14));
        r += band * 0.9;
        g += band * 0.85;
        b += band * 1.1;
        for a in -1..=1 {
            for o in -1..=1 {
                let Some(list) = self.stars.get(&key(li + a, lo + o)) else {
                    continue;
                };
                for &(u, mag, t) in list {
                    let d2 = 2.0 - 2.0 * (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]).min(1.0);
                    let w = mag * libm::exp(-d2 / (SR * SR));
                    if w < 1e-3 {
                        continue;
                    }
                    r += w * (0.8 + 0.4 * t);
                    g += w * 0.9;
                    b += w * (1.2 - 0.4 * t);
                }
            }
        }
        [r, g, b]
    }
}

impl Sky {
    /// Rest-frame temperature given to a star of tint `t ∈ [0, 1)` in blackbody shading: 30 000 K (blue, `t = 0`)
    /// down to 3000 K (red, `t → 1`), geometric in between. A drawing choice, not a stellar population.
    pub fn star_temperature(t: f64) -> f64 {
        3000.0 * libm::pow(10.0, 1.0 - t)
    }

    /// Every star: its direction, its brightness and its [temperature](Self::star_temperature), for a renderer of its own. They are in
    /// order of the cells of latitude and longitude, 2° each way, from the south pole and from −180°.
    pub fn stars(&self) -> Vec<([f64; 3], f64, f64)> {
        let mut keys: Vec<_> = self.stars.keys().copied().collect();
        keys.sort_unstable();
        keys.iter()
            .flat_map(|k| &self.stars[k])
            .map(|&(v, mag, t)| (v, mag, Self::star_temperature(t)))
            .collect()
    }
    /// Radius of a star's disc of light, `exp(−(θ/this)²)`, rad.
    pub const STAR: f64 = SR;

    /// Temperature given to the faint band in blackbody shading.
    pub const BAND_T: f64 = 5000.0;

    /// The colour seen along `v` from a camera that sees the sky shifted by `g = ν_obs/ν_emit`
    /// (see `crate::shift`). `Shade::None` is [`Sky::colour`]; `Bolometric` scales it by `g⁴`; `Blackbody` gives each
    /// star and the band a temperature and draws the blackbody at `gT`, normalised so that at `g = 1` each keeps
    /// its rest luminance (its weight).
    pub fn colour_shaded(
        &self,
        v: [f64; 3],
        g: f64,
        shade: crate::shift::Shade,
        bb: &crate::shift::BlackbodyTable,
    ) -> [f64; 3] {
        use crate::shift::Shade;
        match shade {
            Shade::None => return self.colour(v),
            Shade::Bolometric => {
                let c = self.colour(v);
                let g4 = (g * g) * (g * g);
                return [c[0] * g4, c[1] * g4, c[2] * g4];
            }
            Shade::Blackbody | Shade::Hue => {}
        }
        let lat = libm::asin(v[2].clamp(-1.0, 1.0));
        let lon = libm::atan2(v[1], v[0]);
        let li = (lat / SB).floor() as i64;
        let lo = (lon / SB).floor() as i64;
        let mut out = [0.0f64; 3];
        let mut add = |lum: f64, t: f64| {
            if shade == Shade::Hue {
                let hue = bb.hue(g * t);
                for i in 0..3 {
                    out[i] += lum * hue[i];
                }
                return;
            }
            let rest = bb.rgby(t);
            let seen = bb.rgby(g * t);
            if rest[3] > 0.0 {
                let k = lum / rest[3];
                for i in 0..3 {
                    out[i] += k * seen[i];
                }
            }
        };
        let bd =
            libm::asin((v[0] * self.band[0] + v[1] * self.band[1] + v[2] * self.band[2]).abs());
        let band = 0.05 * libm::exp(-sq(bd / 0.14));
        add(band * 0.9, Self::BAND_T);
        for a in -1..=1 {
            for o in -1..=1 {
                let Some(list) = self.stars.get(&key(li + a, lo + o)) else {
                    continue;
                };
                for &(u, mag, t) in list {
                    let d2 = 2.0 - 2.0 * (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]).min(1.0);
                    let w = mag * libm::exp(-d2 / (SR * SR));
                    if w < 1e-3 {
                        continue;
                    }
                    add(w * 0.9, Self::star_temperature(t));
                }
            }
        }
        out
    }
}

impl Default for Sky {
    fn default() -> Self {
        Sky::new()
    }
}

/// A finished fan render.
pub struct FanFrame {
    /// pixels, `NF` floats each, row-major
    pub data: Vec<f32>,
    /// the disc's edge (rad)
    pub edge: f64,
    /// how each beam ended
    pub ends: Vec<PathEnd>,
    /// seconds spent on (beams, rows, pixels)
    pub timing: [f64; 3],
}

/// Render the fan shot for `model` at `w × h`.
pub fn render(model: Model, w: usize, h: usize, sky_mode: Far) -> FanFrame {
    let t0 = std::time::Instant::now();
    let (rg, radius, c_at, e, c, fov) =
        (1.0, 10.0, [0.0, 0.0, -40.0], [0.0, 15.0, 0.0], 20.0, 100.0);
    let deltas = [
        24.0, 16.0, 12.0, 9.0, 5.0, 0.0, -5.0, -9.0, -12.0, -16.0, -24.0,
    ];
    let ix = Index::new(model, rg);
    let s = [c_at[0] - e[0], c_at[1] - e[1], c_at[2] - e[2]];
    let d = hypot3(s[0], s[1], s[2]);
    let l = nrm(s);
    let right = [1.0, 0.0, 0.0];
    let up = cross(right, l);
    let (e1, e2) = (right, up);
    // 1. the beams
    let body = Body {
        at: c_at,
        rg,
        radius,
        model,
    };
    let beams: Vec<_> = deltas
        .par_iter()
        .map(|&dl| {
            null_path(
                [-70.0, 0.0, c_at[2] + dl],
                [1.0, 0.0, 0.0],
                0.0,
                &body,
                165.0,
                0.002,
                400000,
            )
        })
        .collect();
    const CELL: f64 = 0.5;
    let mut pts: Vec<(u32, f64, f64, f64)> = Vec::new();
    for (bi, b) in beams.iter().enumerate() {
        for i in 0..b.n() {
            pts.push((bi as u32, b.x[3 * i], b.x[3 * i + 2], b.t[i] / c));
        }
    }
    let grid = Grid::build2(&pts, CELL, |p| (p.1, p.2));
    let t1 = t0.elapsed().as_secs_f64();
    // 2. the rows
    let tab = RayTable::build(&Spec {
        d,
        radius,
        ix,
        step: 0.1,
        far: 140.0,
        hit_rows: 1200,
        out_rows: 6000,
        thmax: 1.45,
        frac: 0.05,
        c,
        sky: sky_mode,
    });
    let t2 = t0.elapsed().as_secs_f64();
    // 3. the sky and 4. every pixel
    let sky = Sky::new();
    let f = 1.0 / libm::tan((fov * core::f64::consts::PI) / 360.0);
    let (rin, rout, search) = (0.22, 0.32, 0.35);
    let nn = tab.nn;
    let mut data = vec![0f32; w * h * NF];
    data.par_chunks_mut(w * NF)
        .enumerate()
        .for_each(|(py, row)| {
            let mut best: Vec<(u32, f64, f64, f64)> = Vec::with_capacity(16);
            for px in 0..w {
                let u = ((2.0 * (px as f64 + 0.5)) / w as f64 - 1.0) * (w as f64 / h as f64);
                let v = 1.0 - (2.0 * (py as f64 + 0.5)) / h as f64;
                let dir = nrm([
                    f * l[0] + u * right[0] + v * up[0],
                    f * l[1] + u * right[1] + v * up[1],
                    f * l[2] + u * right[2] + v * up[2],
                ]);
                let cl = dir[0] * l[0] + dir[1] * l[1] + dir[2] * l[2];
                let th = libm::acos(cl.min(1.0));
                let q1 = dir[0] * e1[0] + dir[1] * e1[1] + dir[2] * e1[2];
                let q2 = dir[0] * e2[0] + dir[1] * e2[1] + dir[2] * e2[2];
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
                    let y = e[1] + a * l[1] + p * pd[1];
                    if y.abs() > search {
                        continue;
                    }
                    let x = e[0] + a * l[0] + p * pd[0];
                    let z = e[2] + a * l[2] + p * pd[2];
                    let cx = (x / CELL).floor() as i64;
                    let cz = (z / CELL).floor() as i64;
                    for da in -1..=1 {
                        for db in -1..=1 {
                            for &(bi, bx, bz, bt) in grid.cell2(cx + da, cz + db) {
                                let dx = bx - x;
                                let dz = bz - z;
                                let d2 = dx * dx + dz * dz + y * y;
                                if d2 > search * search {
                                    continue;
                                }
                                match best.iter_mut().find(|q| q.0 == bi) {
                                    Some(q) => {
                                        if d2 < q.1 {
                                            q.1 = d2;
                                            q.2 = bt;
                                            q.3 = tab.t[i0 + j] as f64
                                                + wv * (tab.t[i1 + j] as f64
                                                    - tab.t[i0 + j] as f64);
                                        }
                                    }
                                    None => best.push((
                                        bi,
                                        d2,
                                        bt,
                                        tab.t[i0 + j] as f64
                                            + wv * (tab.t[i1 + j] as f64 - tab.t[i0 + j] as f64),
                                    )),
                                }
                            }
                        }
                    }
                }
                let mut n = 0;
                for &(bi, d2, tb, tk) in &best {
                    let dd = d2.sqrt();
                    let wgt = ((rout - dd) / (rout - rin)).clamp(0.0, 1.0);
                    if wgt <= 0.0 || n >= K {
                        continue;
                    }
                    row[o + 3 + 4 * n] = bi as f32;
                    row[o + 4 + 4 * n] = tb as f32;
                    row[o + 5 + 4 * n] = tk as f32;
                    row[o + 6 + 4 * n] = wgt as f32;
                    n += 1;
                }
                while n < K {
                    row[o + 6 + 4 * n] = 0.0;
                    n += 1;
                }
                if hit {
                    row[o] = -1.0;
                    row[o + 1] = -1.0;
                    row[o + 2] = -1.0;
                } else {
                    let (a, p) = tab.far_dir(lo, hi, wv, th);
                    let kd = nrm([
                        a * l[0] + p * pd[0],
                        a * l[1] + p * pd[1],
                        a * l[2] + p * pd[2],
                    ]);
                    let col = sky.colour(kd);
                    row[o] = col[0] as f32;
                    row[o + 1] = col[1] as f32;
                    row[o + 2] = col[2] as f32;
                }
            }
        });
    let t3 = t0.elapsed().as_secs_f64();
    FanFrame {
        data,
        edge: tab.edge,
        ends: beams.iter().map(|b| b.end).collect(),
        timing: [t1, t2 - t1, t3 - t2],
    }
}
