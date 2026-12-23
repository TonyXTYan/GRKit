//! How accurate the Node renderers' ray table is, measured against the closed forms ([`crate::exact`]).
//!
//! For one eye: the RK4 disc edge against the closed-form one; every row's far direction (RK4 out to σ = 10⁶)
//! against the closed-form sweep; and, along a sample of rows, every node's position and trapezoid light time
//! against the exact primary ray from that point to the eye (`image`: the viewing angle it is seen at, and its
//! light time). Nodes are re-traced in f64 here, so the numbers are the integrator's, not the f32 storage's.

use crate::exact::{Exact, SweepTable};
use crate::js::{hypot2, sq};
use crate::optics::{disc_edge, trace_ray, Index};
use rayon::prelude::*;

/// A scene's eye and table layout.
#[derive(Clone, Copy, Debug)]
pub struct Case {
    /// label
    pub name: &'static str,
    /// the index
    pub ix: Index,
    /// eye's isotropic distance
    pub d: f64,
    /// body's isotropic radius
    pub radius: f64,
    /// node spacing
    pub step: f64,
    /// node reach
    pub far: f64,
    /// RK4 step fraction of the rows
    pub frac: f64,
    /// last row's θ
    pub thmax: f64,
}

/// What [`run`] measured.
#[derive(Clone, Debug, Default)]
pub struct Report {
    /// RK4 edge − closed-form edge, rad
    pub edge_err: f64,
    /// max angle between RK4 and closed-form far directions over the rows, rad
    pub far_max: f64,
    /// median of the same
    pub far_median: f64,
    /// max |θ_row − θ_exact| over sampled nodes, rad
    pub node_theta_max: f64,
    /// median of the same
    pub node_theta_median: f64,
    /// max |T_trapezoid − T_exact| over sampled nodes, light-metres
    pub node_time_max: f64,
    /// median of the same
    pub node_time_median: f64,
    /// nodes compared
    pub nodes: usize,
    /// sweep-table max error with 4096 intervals, rad
    pub table_err: f64,
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Measure a case: `rows` rows spread over the misses as the renderers spread theirs.
pub fn run(c: &Case, rows: usize) -> Report {
    let ex = Exact::new(c.ix, c.d, c.radius);
    let (edge_x, _) = ex.edge();
    let edge = disc_edge(c.d, c.radius, &c.ix, 4.0 * c.d, 0.05);
    let ths: Vec<f64> = (0..rows)
        .map(|i| edge + 1e-7 + (c.thmax - edge) * sq(i as f64 / (rows as f64 - 1.0)))
        .collect();
    let nn = (c.far / c.step).round() as usize;
    let nodes: Vec<f64> = (0..nn).map(|j| (j as f64 + 1.0) * c.step).collect();
    let per: Vec<(f64, Vec<f64>, Vec<f64>)> = ths
        .par_iter()
        .map(|&th| {
            let (co, sn) = (libm::cos(th), libm::sin(th));
            let s = [c.d * co, -c.d * sn];
            // far direction
            let far = trace_ray(s, c.radius, &c.ix, 1e6, &[], |_, _, _| {}, c.frac);
            let fa = [far.k[0] * co - far.k[1] * sn, far.k[0] * sn + far.k[1] * co];
            let fx = ex.far_dir(th);
            let far_err = match (far.hit, fx) {
                (false, Some(k)) => libm::atan2(
                    (fa[0] * k[1] - fa[1] * k[0]).abs(),
                    fa[0] * k[0] + fa[1] * k[1],
                ),
                _ => f64::NAN,
            };
            // nodes, in f64
            let mut pos = vec![[0.0f64; 2]; nn];
            let rr = trace_ray(
                s,
                c.radius,
                &c.ix,
                c.far,
                &nodes,
                |j, x, y| pos[j] = [x * co - y * sn, x * sn + y * co],
                c.frac,
            );
            let last = if rr.hit {
                nn.min((rr.sigma / c.step).floor() as usize)
            } else {
                nn
            };
            let (mut t, mut pa, mut pp, mut pn) = (0.0f64, 0.0f64, 0.0f64, c.ix.n(c.d));
            let (mut eth, mut etm) = (Vec::new(), Vec::new());
            let mut swept = 0.0f64;
            let mut prev_ang = libm::atan2(0.0, -c.d);
            for (j, &[a, p]) in pos.iter().enumerate().take(last) {
                let n = c.ix.n(hypot2(a - c.d, p));
                t += 0.5 * (pn + n) * hypot2(a - pa, p - pp);
                pa = a;
                pp = p;
                pn = n;
                // azimuth swept about the centre so far (only the primary image, sweep ≤ π, is compared)
                let ang = libm::atan2(p, a - c.d);
                let mut dang = ang - prev_ang;
                while dang > core::f64::consts::PI {
                    dang -= 2.0 * core::f64::consts::PI;
                }
                while dang < -core::f64::consts::PI {
                    dang += 2.0 * core::f64::consts::PI;
                }
                swept += dang.abs();
                prev_ang = ang;
                if swept > core::f64::consts::PI - 1e-6 || j < 4 {
                    continue;
                }
                if let Some((th_x, t_x)) = ex.light_time(a, p) {
                    eth.push((th_x - th).abs());
                    etm.push((t_x - t).abs());
                }
            }
            (far_err, eth, etm)
        })
        .collect();
    let far: Vec<f64> = per.iter().map(|x| x.0).filter(|x| x.is_finite()).collect();
    let eth: Vec<f64> = per.iter().flat_map(|x| x.1.iter().copied()).collect();
    let etm: Vec<f64> = per.iter().flat_map(|x| x.2.iter().copied()).collect();
    Report {
        edge_err: edge - edge_x,
        far_max: far.iter().copied().fold(0.0, f64::max),
        far_median: median(far),
        node_theta_max: eth.iter().copied().fold(0.0, f64::max),
        node_theta_median: median(eth.clone()),
        node_time_max: etm.iter().copied().fold(0.0, f64::max),
        node_time_median: median(etm),
        nodes: eth.len(),
        table_err: SweepTable::new(ex, core::f64::consts::PI, 4096).max_error(3, 1e-6),
    }
}
