//! Sky maps of the merger scene for real-time flight: what an observer at one event sees in every direction.
//!
//! A map is traced once per event `(t, x)` and holds, for each direction on a cube map around the **normal
//! observer** of the `t = const` slice (the Eulerian observer, which exists everywhere outside the holes, unlike the
//! static one, which fails in an ergoregion), how the backward ray ended (captured or reached the sky), the sky
//! direction it came from, and the frequency ratio `g = ν_observed / ν_emitted` for a sky at rest at `r_sky`.
//!
//! Looking around and changing speed at that event need no new rays: a rotation picks another direction, and a boost
//! of the observer is an exact Lorentz aberration and Doppler factor of the map (see `observer_frame` in the tests
//! and the browser's composite shader). Only moving through spacetime needs a new map.
//!
//! The rays use the same metric, integrator and capture rules as [`crate::merger`]. [`Tracing::REFERENCE`] is the
//! movie's setting (rtol 1e-6, capture at 1.08 √(r₊² + a²) or 300 M of age) and stays the reference.
//! [`Tracing::PREVIEW`] is the real-time preview's: rtol 1e-4 and a "hug" rule that calls a ray captured once it is
//! older than 80 M and within 2 √(r₊² + a²) of a hole. Both change pixels; the preview is labelled as such.

#![allow(clippy::needless_range_loop)]

use crate::merger::{Scene, Spacetime, CAPTURE_MARGIN, MAX_AGE};
use grkit_methods::binary::{SuperposedKerrSchild, Worldline};
use grkit_metric::metric::{geodesic_rhs, geodesic_rhs_jet, Metric, M4};
use grkit_metric::ode::{integrate, Options, Stop};
use rayon::prelude::*;

/// How rays are traced and when they are called captured.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tracing {
    /// Relative tolerance of the Dormand–Prince 5(4) step control.
    pub rtol: f64,
    /// Absolute tolerance.
    pub atol: f64,
    /// Largest step (affine parameter).
    pub h_max: f64,
    /// A ray traced back further than this (M of coordinate time) is called captured.
    pub max_age: f64,
    /// A ray older than this (M) and within `hug_margin` √(r₊² + a²) of a hole is called captured
    /// (`f64::INFINITY`: never).
    pub hug_age: f64,
    /// See `hug_age`.
    pub hug_margin: f64,
    /// Use the reference geodesic equations (one `f64` and four `Dual` metric evaluations) instead of `Jet4`.
    /// Both give the same bits; the reference is slower.
    pub reference_rhs: bool,
}

impl Tracing {
    /// The movie's setting, unchanged: the reference.
    pub const REFERENCE: Tracing = Tracing {
        rtol: 1e-6,
        atol: 1e-8,
        h_max: 20.0,
        max_age: MAX_AGE,
        hug_age: f64::INFINITY,
        hug_margin: 2.0,
        reference_rhs: false,
    };
    /// The real-time preview's setting (measured 21 Dec 2026 at 112×63 on the movie's camera: 17–24 accepted steps
    /// per ray against 34–141, 0.2–2.6 % of pixels changed by 8 or more levels of 255).
    pub const PREVIEW: Tracing = Tracing {
        rtol: 1e-4,
        atol: 1e-6,
        h_max: 20.0,
        max_age: MAX_AGE,
        hug_age: 80.0,
        hug_margin: 2.0,
        reference_rhs: false,
    };
}

/// How one backward ray ended.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct RayEnd {
    /// 1 captured, 2 reached the sky, 0 unfinished (step limit or failure).
    pub fate: u8,
    /// Unit sky direction the light came from (zero unless `fate == 2`).
    pub dir: [f64; 3],
    /// `ν_observed / ν_emitted` for a sky emitter at rest at the end point (zero unless `fate == 2`).
    pub g: f64,
    /// Accepted integrator steps.
    pub steps: u32,
}

fn holes_at(scene: &Scene, t: f64) -> &SuperposedKerrSchild {
    if t < scene.t_c + 0.5 * scene.blend {
        &scene.pair
    } else {
        &scene.remnant
    }
}

fn near(s: &SuperposedKerrSchild, x: &[f64; 4], margin: f64) -> bool {
    s.holes.iter().any(|h| {
        let (z, _) = h.path.state(x[0]);
        let d2 = (x[1] - z[0]).powi(2) + (x[2] - z[1]).powi(2) + (x[3] - z[2]).powi(2);
        let r = margin * (h.horizon() * h.horizon() + h.a * h.a).sqrt();
        d2 < r * r
    })
}

/// Trace one photon backwards from `x0` with covariant momentum `p0` (normalised so the observer measures unit
/// energy, as [`arriving`] gives it) until it is captured or passes `r_sky`.
pub fn trace(scene: &Scene, x0: [f64; 4], p0: [f64; 4], r_sky: f64, tr: &Tracing) -> RayEnd {
    let st = Spacetime(scene);
    let opts = Options {
        rtol: tr.rtol,
        atol: tr.atol,
        h0: 0.5,
        h_max: tr.h_max,
        max_steps: 20_000,
    };
    let rhs = |y: &[f64; 8]| {
        if tr.reference_rhs {
            geodesic_rhs(&st, y)
        } else {
            geodesic_rhs_jet(&st, y)
        }
    };
    let t_cam = x0[0];
    let y0 = [x0[0], x0[1], x0[2], x0[3], p0[0], p0[1], p0[2], p0[3]];
    let out = integrate(
        rhs,
        y0,
        -1e6,
        opts,
        |y| {
            let xx = [y[0], y[1], y[2], y[3]];
            let holes = holes_at(scene, y[0]);
            let age = t_cam - y[0];
            if near(holes, &xx, CAPTURE_MARGIN)
                || age > tr.max_age
                || (age > tr.hug_age && near(holes, &xx, tr.hug_margin))
            {
                Some(1)
            } else if y[1] * y[1] + y[2] * y[2] + y[3] * y[3] > r_sky * r_sky {
                Some(2)
            } else {
                None
            }
        },
        |_, _| {},
    );
    let mut end = RayEnd {
        steps: out.steps as u32,
        ..Default::default()
    };
    match out.stop {
        Stop::Event(2) => {
            let xx = [out.y[0], out.y[1], out.y[2], out.y[3]];
            let p = [out.y[4], out.y[5], out.y[6], out.y[7]];
            let u = grkit_metric::metric::raise(&st, &xx, &p);
            let l = (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]).sqrt();
            end.fate = 2;
            end.dir = [-u[1] / l, -u[2] / l, -u[3] / l];
            // A sky emitter at rest: u_e = ∂_t / √(−g_tt); it measures E_e = −p_t / √(−g_tt).
            // The observer measured 1, so g = 1 / E_e.
            let g: M4<f64> = st.components(&xx);
            end.g = (-g[0][0]).sqrt() / (-p[0]);
        }
        Stop::Event(1) => end.fate = 1,
        _ => {}
    }
    end
}

/// The normal (Eulerian) observer's orthonormal tetrad at `x`: `e₀ = n` (future unit normal of `t = const`,
/// `n^μ = −g^{μν} ∂_ν t / √(−g^{tt})`), and `e₁ e₂ e₃` by Gram–Schmidt from `∂_x, ∂_y, ∂_z`, which already lie in the
/// slice. Rows are the vectors' contravariant components.
pub fn normal_tetrad<M: Metric>(m: &M, x: &[f64; 4]) -> [[f64; 4]; 4] {
    let g: M4<f64> = m.components(x);
    let gi: M4<f64> = m.inverse_components(x);
    let alpha = 1.0 / (-gi[0][0]).sqrt();
    let mut e = [[0.0; 4]; 4];
    for mu in 0..4 {
        e[0][mu] = -alpha * gi[mu][0];
    }
    let dot = |a: &[f64; 4], b: &[f64; 4]| {
        let mut s = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                s += g[i][j] * a[i] * b[j];
            }
        }
        s
    };
    for k in 1..4 {
        let mut v = [0.0; 4];
        v[k] = 1.0;
        for j in 1..k {
            let c = dot(&v, &e[j]);
            for i in 0..4 {
                v[i] -= c * e[j][i];
            }
        }
        let n = dot(&v, &v).sqrt();
        for i in 0..4 {
            v[i] /= n;
        }
        e[k] = v;
    }
    e
}

/// Covariant momentum of a photon arriving from unit direction `d` (tetrad components) at an observer with tetrad
/// `e`, normalised so that the observer measures unit energy: `k = e₀ − dⁱ eᵢ`, lowered with `g`.
pub fn arriving(g: &M4<f64>, e: &[[f64; 4]; 4], d: [f64; 3]) -> [f64; 4] {
    let mut k = [0.0; 4];
    for i in 0..4 {
        k[i] = e[0][i] - d[0] * e[1][i] - d[1] * e[2][i] - d[2] * e[3][i];
    }
    let mut p = [0.0; 4];
    for a in 0..4 {
        for b in 0..4 {
            p[a] += g[a][b] * k[b];
        }
    }
    p
}

/// Unit direction through the centre of texel `(i, j)` of cube face `face` at `res × res` texels.
///
/// Faces: 0 +x, 1 −x, 2 +y, 3 −y, 4 +z, 5 −z. On each face `(u, v) ∈ (−1, 1)²` with `u = (2i + 1)/res − 1`,
/// `v = (2j + 1)/res − 1`, and the direction is `normalise(axis + u U + v V)` with (axis; U; V):
/// +x (x; y; z), −x (−x; −y; z), +y (y; −x; z), −y (−y; x; z), +z (z; x; y), −z (−z; −x; y).
/// The browser's shader uses the same convention (`cube_face_uv`).
pub fn cube_dir(face: usize, i: usize, j: usize, res: usize) -> [f64; 3] {
    let u = (2 * i + 1) as f64 / res as f64 - 1.0;
    let v = (2 * j + 1) as f64 / res as f64 - 1.0;
    let d = match face {
        0 => [1.0, u, v],
        1 => [-1.0, -u, v],
        2 => [-u, 1.0, v],
        3 => [u, -1.0, v],
        4 => [u, v, 1.0],
        _ => [-u, v, -1.0],
    };
    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    [d[0] / l, d[1] / l, d[2] / l]
}

/// Inverse of [`cube_dir`]: face and `(u, v) ∈ [−1, 1]²` of a direction.
pub fn cube_face_uv(d: [f64; 3]) -> (usize, f64, f64) {
    let (ax, ay, az) = (d[0].abs(), d[1].abs(), d[2].abs());
    if ax >= ay && ax >= az {
        if d[0] > 0.0 {
            (0, d[1] / ax, d[2] / ax)
        } else {
            (1, -d[1] / ax, d[2] / ax)
        }
    } else if ay >= az {
        if d[1] > 0.0 {
            (2, -d[0] / ay, d[2] / ay)
        } else {
            (3, d[0] / ay, d[2] / ay)
        }
    } else if d[2] > 0.0 {
        (4, d[0] / az, d[1] / az)
    } else {
        (5, -d[0] / az, d[1] / az)
    }
}

/// All `6 res²` cube texel directions, in face, row (`j`), column (`i`) order.
pub fn cube_dirs(res: usize) -> Vec<[f64; 3]> {
    let mut out = Vec::with_capacity(6 * res * res);
    for face in 0..6 {
        for j in 0..res {
            for i in 0..res {
                out.push(cube_dir(face, i, j, res));
            }
        }
    }
    out
}

/// A finer gnomonic map around one direction: texel `(i, j)` of `res × res` looks along
/// `normalise(c + tan_half (u a + v b))` with `u = (2i + 1)/res − 1`, `v = (2j + 1)/res − 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Inset {
    /// Centre direction (unit).
    pub c: [f64; 3],
    /// Right axis (unit, ⟂ c).
    pub a: [f64; 3],
    /// Up axis (unit, ⟂ c and a).
    pub b: [f64; 3],
    /// Tangent of the half-width.
    pub tan_half: f64,
    /// Texels per edge.
    pub res: usize,
}

impl Inset {
    /// Centred on `c`, `half_deg` degrees to each side, with `a = normalise(c × ẑ)` (or `x̂` when `c` is along `ẑ`)
    /// and `b = a × c`, so that `b` points up for a view near the horizontal plane.
    pub fn towards(c: [f64; 3], half_deg: f64, res: usize) -> Inset {
        let l = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        let c = [c[0] / l, c[1] / l, c[2] / l];
        let mut a = [c[1], -c[0], 0.0];
        let la = (a[0] * a[0] + a[1] * a[1]).sqrt();
        a = if la < 1e-9 {
            [1.0, 0.0, 0.0]
        } else {
            [a[0] / la, a[1] / la, 0.0]
        };
        let b = [
            a[1] * c[2] - a[2] * c[1],
            a[2] * c[0] - a[0] * c[2],
            a[0] * c[1] - a[1] * c[0],
        ];
        Inset {
            c,
            a,
            b,
            tan_half: half_deg.to_radians().tan(),
            res,
        }
    }
    /// Direction of texel `(i, j)`.
    pub fn dir(&self, i: usize, j: usize) -> [f64; 3] {
        let u = ((2 * i + 1) as f64 / self.res as f64 - 1.0) * self.tan_half;
        let v = ((2 * j + 1) as f64 / self.res as f64 - 1.0) * self.tan_half;
        let d = [
            self.c[0] + u * self.a[0] + v * self.b[0],
            self.c[1] + u * self.a[1] + v * self.b[1],
            self.c[2] + u * self.a[2] + v * self.b[2],
        ];
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        [d[0] / l, d[1] / l, d[2] / l]
    }
    /// All `res²` texel directions, row (`j`) then column (`i`).
    pub fn dirs(&self) -> Vec<[f64; 3]> {
        let mut out = Vec::with_capacity(self.res * self.res);
        for j in 0..self.res {
            for i in 0..self.res {
                out.push(self.dir(i, j));
            }
        }
        out
    }
}

/// Initial photon momenta for the normal observer at `event`, one per direction (tetrad components).
pub fn momenta(scene: &Scene, event: [f64; 4], dirs: &[[f64; 3]]) -> Vec<[f64; 4]> {
    let st = Spacetime(scene);
    let e = normal_tetrad(&st, &event);
    let g: M4<f64> = st.components(&event);
    dirs.iter().map(|&d| arriving(&g, &e, d)).collect()
}

/// Trace the rays arriving at the normal observer at `event` from each direction (one rayon task per ray).
pub fn trace_dirs(
    scene: &Scene,
    event: [f64; 4],
    dirs: &[[f64; 3]],
    r_sky: f64,
    tr: &Tracing,
) -> Vec<RayEnd> {
    momenta(scene, event, dirs)
        .par_iter()
        .map(|&p| trace(scene, event, p, r_sky, tr))
        .collect()
}

/// One event's sky map, `6 × res × res` texels in face, row (`j`), column (`i`) order.
#[derive(Clone, Debug)]
pub struct SkyMap {
    /// Texels per face edge.
    pub res: usize,
    /// The event `(t, x, y, z)`, Kerr–Schild Cartesian of the scene.
    pub event: [f64; 4],
    /// Each texel's ray.
    pub rays: Vec<RayEnd>,
}

/// Each texel's initial photon momentum for the normal observer at `event`.
pub fn map_momenta(scene: &Scene, event: [f64; 4], res: usize) -> Vec<[f64; 4]> {
    momenta(scene, event, &cube_dirs(res))
}

/// Trace the sky map at `event` (one rayon task per texel).
pub fn sky_map(scene: &Scene, event: [f64; 4], res: usize, r_sky: f64, tr: &Tracing) -> SkyMap {
    SkyMap {
        res,
        event,
        rays: trace_dirs(scene, event, &cube_dirs(res), r_sky, tr),
    }
}

/// Compare two maps of the same event and size: rays whose fate differs, and the angle between sky directions where
/// both reached the sky (median, 99th, 99.9th percentile, largest; radians).
#[derive(Clone, Copy, Debug, Default)]
pub struct MapAgreement {
    /// Texels.
    pub texels: usize,
    /// Texels whose fate differs.
    pub fate_differs: usize,
    /// Direction error quantiles (median, p99, p99.9, max).
    pub angle: [f64; 4],
    /// Largest relative error of g where both reached the sky.
    pub g_max_rel: f64,
}

/// See [`MapAgreement`]. `test` may be any map of the same layout (for example the GPU's).
pub fn compare_maps(reference: &[RayEnd], test: &[RayEnd]) -> MapAgreement {
    let mut m = MapAgreement {
        texels: reference.len(),
        ..Default::default()
    };
    let mut ang = vec![];
    for (a, b) in reference.iter().zip(test) {
        if a.fate != b.fate {
            m.fate_differs += 1;
        } else if a.fate == 2 {
            let c = ((a.dir[0] - b.dir[0]).powi(2)
                + (a.dir[1] - b.dir[1]).powi(2)
                + (a.dir[2] - b.dir[2]).powi(2))
            .sqrt();
            ang.push(2.0 * (0.5 * c).min(1.0).asin());
            m.g_max_rel = m.g_max_rel.max(((b.g - a.g) / a.g).abs());
        }
    }
    ang.sort_by(|a, b| a.total_cmp(b));
    let q = |p: f64| {
        if ang.is_empty() {
            0.0
        } else {
            ang[((ang.len() - 1) as f64 * p).round() as usize]
        }
    };
    m.angle = [q(0.5), q(0.99), q(0.999), q(1.0)];
    m
}

/// The scene's orbit tables and constants as little-endian binary for the browser (`merger-scene.bin`), so that it
/// evaluates the same metric as [`Spacetime`]: see the format in the browser's `scene.js`.
///
/// Layout (all `f64` unless noted): magic `b"GRKSCN01"`; `t_c`, `blend`, `t_h`, `capture_margin`, `max_age`; then
/// three holes (pair hole 1, pair hole 2, remnant), each `m`, `a`, `f`, `n` (as `f64`), then `t[n]`, `r[n]`,
/// `Φ[n]`, `r''[n]`, `Φ''[n]`.
pub fn scene_binary(scene: &Scene) -> Vec<u8> {
    let mut out = b"GRKSCN01".to_vec();
    let put = |v: f64, out: &mut Vec<u8>| out.extend_from_slice(&v.to_le_bytes());
    for v in [scene.t_c, scene.blend, scene.t_h, CAPTURE_MARGIN, MAX_AGE] {
        put(v, &mut out);
    }
    for h in scene.pair.holes.iter().chain(scene.remnant.holes.iter()) {
        let Worldline::Table {
            t,
            r,
            phi,
            r2,
            phi2,
            f,
        } = &h.path
        else {
            panic!("tabulated worldlines only");
        };
        for v in [h.m, h.a, *f, t.len() as f64] {
            put(v, &mut out);
        }
        for col in [t, r, phi, r2, phi2] {
            for &v in col.iter() {
                put(v, &mut out);
            }
        }
    }
    out
}
