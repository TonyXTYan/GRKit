//! Quadrature for the bounded remainder of the radial `φ` integral: 16-node Gauss–Legendre panels ([`gauss`]), whose
//! ends the integrand's own singularities set ([`reach`]). Adaptive Gauss–Kronrod (7–15) ([`integrate`]) stays for
//! integrands whose singularities nobody has listed.
#![allow(clippy::excessive_precision)] // nodes and weights as published (QUADPACK), rounded by the compiler

use super::cx::C64;

const XGK: [f64; 8] = [
    0.991455371120812639206854697526329,
    0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,
    0.741531185599394439863864773280788,
    0.586087235467691130294144845693013,
    0.405845151377397166906606412076961,
    0.207784955007898467600689403773245,
    0.0,
];
const WGK: [f64; 8] = [
    0.022935322010529224963732008058970,
    0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,
    0.140653259715525918745189590510238,
    0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,
    0.204432940075298892414161999234649,
    0.209482141084727828012999174891714,
];
const WG: [f64; 4] = [
    0.129484966168869693270611432679082,
    0.279705391489276667901467771423780,
    0.381830050505118944950369775488975,
    0.417959183673469387755102040816327,
];

/// The positive half of the 16 Gauss–Legendre nodes on `[-1, 1]`, largest first, and their weights (mpmath, 45 digits).
const XGL: [f64; 8] = [
    0.989400934991649932596154173450,
    0.944575023073232576077988415535,
    0.865631202387831743880467897712,
    0.755404408355003033895101194847,
    0.617876244402643748446671764049,
    0.458016777657227386342419442984,
    0.281603550779258913230460501460,
    0.0950125098376374401853193354250,
];
const WGL: [f64; 8] = [
    0.0271524594117540948517805724560,
    0.0622535239386478928628438369944,
    0.0951585116824927848099251076022,
    0.124628971255533872052476282192,
    0.149595988816576732081501730547,
    0.169156519395002538189312079030,
    0.182603415044923588866763667969,
    0.189450610455068496285396723208,
];

fn gk<F: FnMut(f64) -> f64>(f: &mut F, a: f64, b: f64) -> (f64, f64) {
    let c = 0.5 * (a + b);
    let h = 0.5 * (b - a);
    let fc = f(c);
    let mut k = WGK[7] * fc;
    let mut g = WG[3] * fc;
    for i in 0..7 {
        let x = h * XGK[i];
        let s = f(c - x) + f(c + x);
        k += WGK[i] * s;
        if i % 2 == 1 {
            g += WG[i / 2] * s;
        }
    }
    (k * h, ((k - g) * h).abs())
}

/// Lanes per batched panel: the 16 Gauss–Legendre nodes.
pub const LANES: usize = 16;

/// Half the sum of the axes of the smallest ellipse, in units of the panel, that a singularity may lie on: see [`reach`].
const KAPPA: f64 = 1.6;

/// How far a panel that starts at `0` may go along the real axis if `f` is singular at `p` (and its conjugate).
///
/// The error of the 16-node rule falls like `ρ^−32`, with `ρ` that of the largest ellipse with foci at the panel's ends
/// inside which `f` is analytic (Trefethen, *Approximation Theory and Approximation Practice*, ch. 19). A point is
/// outside if the sum of its distances to the ends is above `κ` times the length, `κ = ½(ρ + 1/ρ)`. With one end at 0
/// and the other at `L` that is a linear equation for `L`. Here `κ = 1.6`, `ρ = 2.85`, `ρ^−32 = 3e−15`.
#[inline]
pub fn reach(p: C64) -> f64 {
    2.0 * (KAPPA * p.abs() - p.re) / (KAPPA * KAPPA - 1.0)
}

/// `∫_a^b f` by the 16-node Gauss–Legendre rule.
pub fn gauss<F: FnMut(f64) -> f64>(mut f: F, a: f64, b: f64) -> f64 {
    let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = 0.0;
    for i in 0..8 {
        let x = h * XGL[i];
        sum += WGL[i] * (f(c - x) + f(c + x));
    }
    sum * h
}

/// [`gauss`] with the integrand evaluated a whole panel at a time: `f(x, y)` fills `y[j] = f(x[j])` for all [`LANES`]
/// lanes. Written as plain lane loops so the compiler can put the lanes in SIMD registers. The sums run in the same
/// order, so the two agree bit for bit when the batched integrand agrees with `f` lane by lane.
pub fn gauss_batch<F: FnMut(&[f64; LANES], &mut [f64; LANES])>(mut f: F, a: f64, b: f64) -> f64 {
    let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
    let (mut x, mut y) = ([0.0; LANES], [0.0; LANES]);
    for i in 0..8 {
        let d = h * XGL[i];
        x[2 * i] = c - d;
        x[2 * i + 1] = c + d;
    }
    f(&x, &mut y);
    let mut sum = 0.0;
    for i in 0..8 {
        sum += WGL[i] * (y[2 * i] + y[2 * i + 1]);
    }
    sum * h
}

/// `∫_a^b f` to an absolute error of about `tol` (estimated by the Kronrod–Gauss difference), bisecting where
/// the estimate fails, to depth 40. Returns `(value, error estimate, evaluations)`.
pub fn integrate<F: FnMut(f64) -> f64>(mut f: F, a: f64, b: f64, tol: f64) -> (f64, f64, u32) {
    adapt(|lo, hi| gk(&mut f, lo, hi), a, b, tol)
}

fn adapt<P: FnMut(f64, f64) -> (f64, f64)>(
    mut panel: P,
    a: f64,
    b: f64,
    tol: f64,
) -> (f64, f64, u32) {
    // depth-first with at most one pending sibling per level: 42 slots cover depth 40
    let mut stack = [(0.0f64, 0.0f64, 0u32); 42];
    stack[0] = (a, b, 0);
    let mut top = 1;
    let (mut sum, mut err, mut evals) = (0.0, 0.0, 0u32);
    let w = (b - a).abs();
    while top > 0 {
        top -= 1;
        let (lo, hi, depth) = stack[top];
        let (v, e) = panel(lo, hi);
        evals += 15;
        if e <= tol * ((hi - lo).abs() / w).max(1e-6) || depth >= 40 || !e.is_finite() {
            sum += v;
            err += e;
        } else {
            let mid = 0.5 * (lo + hi);
            stack[top] = (lo, mid, depth + 1);
            stack[top + 1] = (mid, hi, depth + 1);
            top += 2;
        }
    }
    (sum, err, evals)
}
