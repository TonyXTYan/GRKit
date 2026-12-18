//! The closed forms behind the ray table, for one eye: exact where every ray goes on the sky, where the dark
//! disc ends, and how long light takes from any point to the eye.
//!
//! By symmetry everything an eye at isotropic distance `D` sees depends on one angle. For a ray leaving the eye at
//! angle θ from the centre's direction, the impact parameter is `b = n(D) D sin θ` (GR: `b = r sin θ/√(1 − 2m/r)`
//! with `r` areal; patch: `b = (D + 2m) sin θ`), and the azimuth it sweeps out to infinity is
//!
//! * GR: one or two incomplete elliptic integrals, each a Carlson `R_F` (`grkit-schwarzschild`);
//! * patch: `(2b/√a) asin √(…)` in elementary functions (`grkit-match`).
//!
//! [`SweepTable`] tabulates that sweep against θ for drawing, with a cubic in a stretched variable, and states its
//! error by testing it against the closed form between every pair of nodes. Near a hole's shadow the sweep grows
//! as `−ln(θ − θ_c)`; the table's variable there is `ln(θ − θ_c)`, in which the sweep is nearly linear, so the
//! divergence costs nothing. A surface outside the photon sphere (every scene of the demo) has no divergence: the
//! sweep is smooth up to the grazing ray.
//!
//! [`Exact::light_time`] is the other half: the primary ray from a point (a laser's, a star's) to the eye, by one
//! 1-D root in `b` (`Schwarzschild::image`, `Patch::image`), giving the viewing angle and the light time exactly.
//! It is what the crate checks the RK4 ray table against.

use crate::optics::{Index, Model};
use grkit_match::{gr_view, Patch, Seen};
use grkit_schwarzschild::Schwarzschild;

/// What bounds the dark disc.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeKind {
    /// the grazing ray of a surface (GR: outside the photon sphere): the sweep is smooth there
    Surface,
    /// the photon sphere's critical ray (a hole, or a surface inside `3m`): the sweep diverges logarithmically
    PhotonSphere,
}

/// One eye and one body, both static.
#[derive(Clone, Copy, Debug)]
pub struct Exact {
    /// the index (model and `m`)
    pub ix: Index,
    /// eye's isotropic distance from the centre
    pub d: f64,
    /// body's isotropic radius (≤ the horizon's for a hole)
    pub radius: f64,
}

impl Exact {
    /// An eye at isotropic distance `d` from a body of isotropic radius `radius`.
    pub fn new(ix: Index, d: f64, radius: f64) -> Self {
        Exact { ix, d, radius }
    }

    fn gr(&self) -> Schwarzschild {
        Schwarzschild::new(self.ix.m)
    }

    /// The sweep from the eye out to infinity of the ray seen at `theta`, or `None` if it ends on the body.
    pub fn sweep(&self, theta: f64) -> Option<f64> {
        let seen = match self.ix.model {
            Model::Gr => {
                let s = self.gr();
                gr_view(
                    &s,
                    s.areal_radius(self.d),
                    theta,
                    s.areal_radius(self.radius),
                )
            }
            Model::Patch => Patch::new(self.ix.m).view(self.d, theta, self.radius),
        };
        match seen {
            Seen::Sky { sweep } => Some(sweep),
            Seen::Body => None,
        }
    }

    /// The far direction of the ray seen at `theta`, as (along the eye→centre axis, across it towards the ray's
    /// side): the eye is at position angle π about the centre and the ray turns clockwise, ending at position
    /// angle π − sweep.
    pub fn far_dir(&self, theta: f64) -> Option<[f64; 2]> {
        self.sweep(theta).map(|sw| [-libm::cos(sw), libm::sin(sw)])
    }

    /// The edge of the dark disc (rad from the centre's direction), in closed form, and what makes it. Inside the
    /// photon sphere (`2m < r_o < 3m`, `surface ≤ 3m`) the shadow covers more than half the sky (`π − asin(...)`).
    /// NaN if the observer lies at or inside the horizon or surface.
    pub fn edge(&self) -> (f64, EdgeKind) {
        let m = self.ix.m;
        match self.ix.model {
            Model::Gr => {
                let s = self.gr();
                let (ro, surf) = (s.areal_radius(self.d), s.areal_radius(self.radius));
                let (b, kind) = if surf > 3.0 * m {
                    (s.impact_parameter(surf, 1.0), EdgeKind::Surface)
                } else {
                    (s.critical_impact_parameter(), EdgeKind::PhotonSphere)
                };
                if ro.is_nan() || ro <= 2.0 * m || (surf > 2.0 * m && ro <= surf) {
                    return (f64::NAN, kind);
                }
                let th = libm::asin((b * (1.0 - 2.0 * m / ro).sqrt() / ro).min(1.0));
                let angle = if kind == EdgeKind::PhotonSphere && ro < 3.0 * m {
                    core::f64::consts::PI - th
                } else {
                    th
                };
                (angle, kind)
            }
            Model::Patch => {
                // the patch has no photon sphere; with no surface the disc is the rays with b ≤ 2m
                let r = self.radius.max(0.0);
                if self.d.is_nan() || self.d <= r {
                    return (f64::NAN, EdgeKind::Surface);
                }
                let b = Patch::new(m).capture_impact_parameter(r);
                (
                    libm::asin((b / (self.d + 2.0 * m)).min(1.0)),
                    EdgeKind::Surface,
                )
            }
        }
    }

    /// The primary ray (sweep ≤ π) from a static point to the eye: the point is at `(a, p)` in the eye's frame
    /// (eye at the origin, centre at `(D, 0)`, isotropic). Returns `(θ, c t)`: the angle from the centre's
    /// direction at which the eye sees it and the coordinate light time. `None` where the closed forms do not
    /// apply (GR: an end inside the photon sphere).
    pub fn light_time(&self, a: f64, p: f64) -> Option<(f64, f64)> {
        let (dx, dy) = (a - self.d, p.abs());
        let rho = (dx * dx + dy * dy).sqrt();
        let dphi = libm::atan2(dy, -dx);
        match self.ix.model {
            Model::Gr => {
                let s = self.gr();
                let im = s.image(s.areal_radius(rho), s.areal_radius(self.d), dphi, 0);
                if !im.time.is_finite() {
                    return None;
                }
                Some((libm::atan2(im.sin_obs, im.cos_obs), im.time))
            }
            Model::Patch => {
                let pt = Patch::new(self.ix.m);
                let (b, ct) = pt.image(rho, self.d, dphi);
                if !ct.is_finite() {
                    return None;
                }
                let (near, far) = if rho <= self.d {
                    (rho, self.d)
                } else {
                    (self.d, rho)
                };
                let turns = dphi > pt.sweep_from_turning(pt.impact_parameter(near, 1.0), far);
                let outward = turns || rho < self.d;
                let th = libm::asin((b / (self.d + 2.0 * self.ix.m)).min(1.0));
                Some((
                    if outward {
                        th
                    } else {
                        core::f64::consts::PI - th
                    },
                    ct,
                ))
            }
        }
    }
}

/// The sweep to infinity against θ, from just past the disc's edge to `theta_max`, for drawing.
pub struct SweepTable {
    ex: Exact,
    kind: EdgeKind,
    edge: f64,
    theta_max: f64,
    lo: f64,
    vals: Vec<f64>,
}

/// Smallest `θ − edge` the table starts at: 10⁻¹³, doubled until the closed form says the ray escapes (at the
/// edge itself the f64 impact parameter can land on either side). A hole's log-stretched table clamps below it.
/// Returns NaN if no ray in `(edge, theta_max]` escapes (e.g. observer inside the photon sphere, where
/// `Schwarzschild::launch` does not apply).
fn first_gap(ex: &Exact, edge: f64, theta_max: f64) -> f64 {
    let span = theta_max - edge;
    if !(span > 0.0 && span.is_finite()) {
        return f64::NAN;
    }
    let mut d = 1e-13;
    while ex.sweep(edge + d).is_none() {
        d *= 2.0;
        if d >= span || !d.is_finite() {
            return if ex.sweep(theta_max).is_some() {
                span
            } else {
                f64::NAN
            };
        }
    }
    d
}

impl SweepTable {
    /// `n` intervals (`n + 1` nodes, `n ≥ 3`).
    pub fn new(ex: Exact, theta_max: f64, n: usize) -> SweepTable {
        let (edge, kind) = ex.edge();
        let lo = edge + first_gap(&ex, edge, theta_max);
        let mut t = SweepTable {
            ex,
            kind,
            edge,
            theta_max,
            lo,
            vals: Vec::new(),
        };
        t.vals = (0..=n).map(|i| t.exact_at(i as f64 / n as f64)).collect();
        t
    }

    fn theta_of(&self, s: f64) -> f64 {
        match self.kind {
            EdgeKind::Surface => self.lo + (self.theta_max - self.lo) * s * s,
            EdgeKind::PhotonSphere => {
                let (span, g) = (self.theta_max - self.edge, self.lo - self.edge);
                (self.edge + g * libm::exp(s * libm::log(span / g))).min(self.theta_max)
            }
        }
    }

    fn s_of(&self, theta: f64) -> f64 {
        let s = match self.kind {
            EdgeKind::Surface => ((theta - self.lo) / (self.theta_max - self.lo))
                .max(0.0)
                .sqrt(),
            EdgeKind::PhotonSphere => {
                let (span, g) = (self.theta_max - self.edge, self.lo - self.edge);
                libm::log((theta - self.edge).max(g) / g) / libm::log(span / g)
            }
        };
        s.clamp(0.0, 1.0)
    }

    fn exact_at(&self, s: f64) -> f64 {
        self.ex.sweep(self.theta_of(s)).unwrap_or(f64::NAN)
    }

    /// The disc's edge and what makes it.
    pub fn edge(&self) -> (f64, EdgeKind) {
        (self.edge, self.kind)
    }

    /// The tabulated sweep at `theta` (cubic Lagrange in the stretched variable); `None` on the disc.
    pub fn eval(&self, theta: f64) -> Option<f64> {
        if theta <= self.edge {
            return None;
        }
        let n = self.vals.len() - 1;
        let x = self.s_of(theta) * n as f64;
        let i = (x.floor() as usize).clamp(1, n - 2);
        let u = x - i as f64; // nodes at -1, 0, 1, 2 relative to i
        let (f0, f1, f2, f3) = (
            self.vals[i - 1],
            self.vals[i],
            self.vals[i + 1],
            self.vals[i + 2],
        );
        Some(
            -f0 * u * (u - 1.0) * (u - 2.0) / 6.0 + f1 * (u + 1.0) * (u - 1.0) * (u - 2.0) / 2.0
                - f2 * (u + 1.0) * u * (u - 2.0) / 2.0
                + f3 * (u + 1.0) * u * (u - 1.0) / 6.0,
        )
    }

    /// The largest |table − closed form| at `k` points inside every interval, skipping points within `gap` rad of
    /// the edge, rad (a NaN counts as infinite). Near a photon sphere the sweep goes like −ln(θ − θ_c), so the
    /// closed form itself moves by about θ ε / (θ − θ_c) for a one-ulp change of θ; below `θ − θ_c ≈ 10⁻⁶` that
    /// conditioning, not the table, sets the error, so the stated bounds use `gap = 10⁻⁶` for a hole.
    pub fn max_error(&self, k: usize, gap: f64) -> f64 {
        let n = self.vals.len() - 1;
        let mut worst = 0.0f64;
        for i in 0..n {
            for q in 1..=k {
                let s = (i as f64 + q as f64 / (k as f64 + 1.0)) / n as f64;
                let th = self.theta_of(s);
                if th - self.edge < gap {
                    continue;
                }
                if let (Some(a), Some(b)) = (self.eval(th), self.ex.sweep(th)) {
                    let e = (a - b).abs();
                    worst = if e.is_nan() {
                        f64::INFINITY
                    } else {
                        worst.max(e)
                    };
                }
            }
        }
        worst
    }
}
