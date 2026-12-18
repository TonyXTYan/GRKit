//! Adaptive Gauss–Kronrod (7–15) quadrature, used only for the bounded remainder of the radial `φ` integral.
#![allow(clippy::excessive_precision)] // nodes and weights as published (QUADPACK), rounded by the compiler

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

/// Lanes per batched Gauss–Kronrod panel: the 15 nodes padded to 16.
pub const LANES: usize = 16;

/// `∫_a^b f` to an absolute error of about `tol` (estimated by the Kronrod–Gauss difference), bisecting where
/// the estimate fails, to depth 40. Returns `(value, error estimate, evaluations)`.
///
/// The panels are visited depth first, last pushed first; [`integrate_batch`] visits them in the same order and
/// sums in the same order, so the two agree bit for bit when the batched integrand agrees with `f` lane by lane.
pub fn integrate<F: FnMut(f64) -> f64>(mut f: F, a: f64, b: f64, tol: f64) -> (f64, f64, u32) {
    adapt(|lo, hi| gk(&mut f, lo, hi), a, b, tol)
}

/// [`integrate`] with the integrand evaluated a whole panel at a time: `f(x, y)` fills `y[j] = f(x[j])` for
/// all [`LANES`] lanes (lane 15 is padding at the panel centre). Written as plain lane loops so the compiler
/// can put the lanes in SIMD registers; every lane does exactly the scalar arithmetic, in the scalar order.
pub fn integrate_batch<F: FnMut(&[f64; LANES], &mut [f64; LANES])>(
    mut f: F,
    a: f64,
    b: f64,
    tol: f64,
) -> (f64, f64, u32) {
    adapt(|lo, hi| gk_batch(&mut f, lo, hi), a, b, tol)
}

fn gk_batch<F: FnMut(&[f64; LANES], &mut [f64; LANES])>(f: &mut F, a: f64, b: f64) -> (f64, f64) {
    let c = 0.5 * (a + b);
    let h = 0.5 * (b - a);
    // lane 0: centre; lanes 1 + 2i, 2 + 2i: c − x_i, c + x_i; lane 15: padding (centre again)
    let mut x = [c; LANES];
    for i in 0..7 {
        let xi = h * XGK[i];
        x[1 + 2 * i] = c - xi;
        x[2 + 2 * i] = c + xi;
    }
    let mut y = [0.0; LANES];
    f(&x, &mut y);
    let fc = y[0];
    let mut k = WGK[7] * fc;
    let mut g = WG[3] * fc;
    for i in 0..7 {
        let s = y[1 + 2 * i] + y[2 + 2 * i];
        k += WGK[i] * s;
        if i % 2 == 1 {
            g += WG[i / 2] * s;
        }
    }
    (k * h, ((k - g) * h).abs())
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
