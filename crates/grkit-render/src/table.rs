//! The table of rays from the eye that every frame uses: by symmetry the ray leaving the eye at angle θ from the
//! body's direction stays in the plane of the eye, the body and the ray, and its shape there depends on θ alone,
//! so one row per θ covers every pixel. This is what the Node renderers already do; it is ported here as is
//! (rows in θ, nodes every `step` of isotropic path length σ, light time back to the eye by the trapezoid rule on
//! `n`, the far direction), with the rows traced in parallel.
//!
//! The far direction (where a ray that misses the body ends up on the sky) can come from the Node method (RK4 out to
//! σ = 10⁶) or from the closed forms ([`Far::Exact`]): GR's sweep by Carlson's `R_F` (`grkit-schwarzschild`) and the
//! patch's in elementary functions (`grkit-match`).

use crate::exact::{Exact, SweepTable};
use crate::js::{hypot2, sq};
use crate::optics::{disc_edge, trace_ray, Index};
use rayon::prelude::*;

/// Where a ray that misses the body ends on the sky.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Far {
    /// as the Node renderers: RK4 out to σ = 10⁶ (the residual bend beyond is under 10⁻⁶ rad)
    Rk4,
    /// the closed-form sweep from the eye to infinity at each row (exact to rounding), interpolated between rows
    Exact,
    /// the closed-form sweep at each pixel's own angle, through a [`SweepTable`] (no row interpolation)
    Pixel,
}

/// The rows' layout and the scene.
#[derive(Clone, Copy, Debug)]
pub struct Spec {
    /// eye's distance from the centre (isotropic)
    pub d: f64,
    /// body's radius (isotropic)
    pub radius: f64,
    /// the index
    pub ix: Index,
    /// node spacing in σ
    pub step: f64,
    /// how far the nodes go
    pub far: f64,
    /// rows on the disc (θ < edge)
    pub hit_rows: usize,
    /// rows off the disc, crowded quadratically at the edge
    pub out_rows: usize,
    /// the last row's θ
    pub thmax: f64,
    /// RK4 step fraction for the rows
    pub frac: f64,
    /// stored light time is `t / c` (1 for light-metres)
    pub c: f64,
    /// how to find the far direction
    pub sky: Far,
}

/// The rows of one frame.
pub struct RayTable {
    /// rows
    pub rows: usize,
    /// nodes per row
    pub nn: usize,
    /// θ of each row
    pub row_th: Vec<f64>,
    /// node position along the eye→centre axis (f32, as the Node renderers store it)
    pub a: Vec<f32>,
    /// node position across the axis
    pub p: Vec<f32>,
    /// light time from the node back to the eye
    pub t: Vec<f32>,
    /// usable nodes in each row (up to the surface)
    pub n_end: Vec<i32>,
    /// whether each row ends on the body
    pub hit: Vec<u8>,
    /// far direction along the axis
    pub ka: Vec<f64>,
    /// far direction across the axis
    pub kp: Vec<f64>,
    /// the disc's edge, rad from the centre's direction
    pub edge: f64,
    /// the per-pixel sweep table ([`Far::Pixel`])
    pub sweep: Option<SweepTable>,
}

/// The sweep from an eye at isotropic distance `d` looking at angle `theta` from the centre, out to infinity, by
/// the closed forms; `None` if the ray ends on the body.
pub fn exact_sweep(ix: &Index, d: f64, radius: f64, theta: f64) -> Option<f64> {
    Exact::new(*ix, d, radius).sweep(theta)
}

impl RayTable {
    /// Build the rows (`rowTh`, the RK4 nodes, the trapezoid light time, the far direction) in parallel.
    pub fn build(sp: &Spec) -> RayTable {
        let d = sp.d;
        let edge = disc_edge(d, sp.radius, &sp.ix, 4.0 * d, 0.05);
        let nn = (sp.far / sp.step).round() as usize;
        let rows = sp.hit_rows + sp.out_rows;
        let hit_f = sp.hit_rows as f64;
        let row_th: Vec<f64> = (0..rows)
            .map(|i| {
                let fi = i as f64;
                if i < sp.hit_rows {
                    edge * (fi + 0.5) / hit_f
                } else {
                    edge + 1e-7 + (sp.thmax - edge) * sq((fi - hit_f) / (sp.out_rows as f64 - 1.0))
                }
            })
            .collect();
        let nodes: Vec<f64> = (0..nn).map(|j| (j as f64 + 1.0) * sp.step).collect();
        let mut a = vec![0f32; rows * nn];
        let mut p = vec![0f32; rows * nn];
        let mut t = vec![0f32; rows * nn];
        let per: Vec<(i32, u8, f64, f64)> = a
            .par_chunks_mut(nn)
            .zip(p.par_chunks_mut(nn))
            .zip(t.par_chunks_mut(nn))
            .enumerate()
            .map(|(i, ((ar, pr), tr))| {
                let th = row_th[i];
                let co = libm::cos(th);
                let sn = libm::sin(th);
                let s = [d * co, -d * sn];
                let rr = trace_ray(
                    s,
                    sp.radius,
                    &sp.ix,
                    sp.far,
                    &nodes,
                    |j, x, y| {
                        ar[j] = (x * co - y * sn) as f32;
                        pr[j] = (x * sn + y * co) as f32;
                    },
                    sp.frac,
                );
                let last = if rr.hit {
                    (nn as f64).min((rr.sigma / sp.step).floor()) as i32
                } else {
                    nn as i32
                };
                let (mut tt, mut pa, mut pp, mut pn) = (0.0f64, 0.0f64, 0.0f64, sp.ix.n(d));
                for j in 0..nn {
                    let aa = ar[j] as f64;
                    let ppj = pr[j] as f64;
                    let n = sp.ix.n(hypot2(aa - d, ppj));
                    tt += 0.5 * (pn + n) * hypot2(aa - pa, ppj - pp);
                    pa = aa;
                    pp = ppj;
                    pn = n;
                    tr[j] = (tt / sp.c) as f32;
                }
                let (mut ka, mut kp) = (0.0, 0.0);
                if !rr.hit {
                    let exact = if sp.sky != Far::Rk4 {
                        exact_sweep(&sp.ix, d, sp.radius, th)
                    } else {
                        None
                    };
                    match exact {
                        // in the (along, across) frame the centre is at (D, 0) and the eye at position angle π from
                        // it; the ray sweeps clockwise, so it ends at position angle π − sweep, going radially out
                        Some(sw) => {
                            ka = -libm::cos(sw);
                            kp = libm::sin(sw);
                        }
                        None => {
                            let k =
                                trace_ray(s, sp.radius, &sp.ix, 1e6, &[], |_, _, _| {}, sp.frac).k;
                            ka = k[0] * co - k[1] * sn;
                            kp = k[0] * sn + k[1] * co;
                        }
                    }
                }
                (last, rr.hit as u8, ka, kp)
            })
            .collect();
        let mut n_end = Vec::with_capacity(rows);
        let mut hit = Vec::with_capacity(rows);
        let mut ka = Vec::with_capacity(rows);
        let mut kp = Vec::with_capacity(rows);
        for (l, h, x, y) in per {
            n_end.push(l);
            hit.push(h);
            ka.push(x);
            kp.push(y);
        }
        let sweep = if sp.sky == Far::Pixel {
            Some(SweepTable::new(
                Exact::new(sp.ix, d, sp.radius),
                core::f64::consts::PI,
                4096,
            ))
        } else {
            None
        };
        RayTable {
            rows,
            nn,
            row_th,
            a,
            p,
            t,
            n_end,
            hit,
            ka,
            kp,
            edge,
            sweep,
        }
    }

    /// The far direction (along, across) of the ray seen at `th`, between rows `lo`, `hi` at weight `wv`: from the
    /// rows, or (with [`Far::Pixel`]) from the sweep table at `th` itself.
    #[inline]
    pub fn far_dir(&self, lo: usize, hi: usize, wv: f64, th: f64) -> (f64, f64) {
        if let Some(sw) = self.sweep.as_ref().and_then(|t| t.eval(th)) {
            return (-libm::cos(sw), libm::sin(sw));
        }
        (
            self.ka[lo] + wv * (self.ka[hi] - self.ka[lo]),
            self.kp[lo] + wv * (self.kp[hi] - self.kp[lo]),
        )
    }

    /// The fractional row of a viewing angle: `(lo, hi, w, hit)`, the Node renderers' binary search, with the
    /// weight snapped to the nearer row where one row ends on the body and the other does not.
    #[inline]
    pub fn locate(&self, th: f64) -> (usize, usize, f64, bool) {
        let (mut lo, mut hi) = (0usize, self.rows - 1);
        while hi - lo > 1 {
            let m = (lo + hi) >> 1;
            if self.row_th[m] <= th {
                lo = m;
            } else {
                hi = m;
            }
        }
        let mut wv = ((th - self.row_th[lo]) / (self.row_th[hi] - self.row_th[lo])).clamp(0.0, 1.0);
        if self.hit[lo] != self.hit[hi] {
            wv = if wv < 0.5 { 0.0 } else { 1.0 };
        }
        let hit = if wv < 0.5 { self.hit[lo] } else { self.hit[hi] };
        (lo, hi, wv, hit != 0)
    }
}
