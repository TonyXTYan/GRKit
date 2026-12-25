//! The matter a prescribed metric would need, `T_μν = G_μν/8π`.
//!
//! Densities are lengths⁻² and energies are lengths (G = c = 1). "Eulerian" observers are those normal to the
//! slices of constant `t`; they fall freely.

use crate::bubble::{Bubble, Flow};
use crate::shape::{norm, Shape};
use core::f64::consts::PI;
use grkit_metric::metric::{ricci, Metric, M4};
use grkit_metric::real::{Dual, Real};

/// Einstein tensor `G_μν = R_μν − ½ g_μν R` of any metric, from its exact derivatives. `G_μν = 8π T_μν` (no Λ).
pub fn einstein<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> M4<T> {
    let rc = ricci(m, x);
    let (g, gi): (M4<T>, M4<T>) = (m.components(x), m.inverse_components(x));
    let mut r = T::cst(0.0);
    for a in 0..4 {
        for b in 0..4 {
            r = r + gi[a][b] * rc[a][b];
        }
    }
    let h = T::cst(0.5) * r;
    let mut out = rc;
    for a in 0..4 {
        for b in 0..4 {
            out[a][b] = rc[a][b] - h * g[a][b];
        }
    }
    out
}

/// `T_μν u^μ w^ν` for the matter behind metric `m` at `x`, through the full Einstein tensor.
///
/// With `u = w` an observer's four-velocity this is the energy density they measure; with a null vector, the
/// quantity that the null energy condition wants to be ≥ 0.
pub fn stress<M: Metric>(m: &M, x: &[f64; 4], u: &[f64; 4], w: &[f64; 4]) -> f64 {
    let g = einstein(m, x);
    let mut s = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            s += g[a][b] * u[a] * w[b];
        }
    }
    s / (8.0 * PI)
}

/// Rate of strain of the Eulerian observers, `θ_ij = ½(∂_i β_j + ∂_j β_i)`, at `d` from the centre.
///
/// `∂β` by duals. It is minus the slices' extrinsic curvature in the sign of Misner, Thorne & Wheeler.
pub fn strain<S: Shape>(b: &Bubble<S>, d: &[f64; 3]) -> [[f64; 3]; 3] {
    let mut db = [[0.0; 3]; 3]; // [i][j] = ∂_i β_j
    for i in 0..3 {
        let mut p = d.map(Dual::constant);
        p[i].d = 1.0;
        db[i] = b.beta(&p).map(|c| c.d);
    }
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = 0.5 * (db[i][j] + db[j][i]);
        }
    }
    out
}

/// Expansion `θ = ∇_μ n^μ` of the Eulerian observers at `d` from the centre, closed form: `v f′ X/r` for
/// Alcubierre's flow (negative ahead, positive behind), 0 for Natário's.
pub fn expansion<S: Shape>(b: &Bubble<S>, d: &[f64; 3]) -> f64 {
    let r = norm(d);
    match b.flow {
        Flow::Alcubierre if r > 0.0 => b.v * b.shape.radial(r).1 * d[0] / r,
        _ => 0.0,
    }
}

/// Energy density for the Eulerian observers at `d` from the centre, closed form:
///
/// - Alcubierre: `−(v²/32π) f′² ρ²/r²`, with `ρ² = y² + z²` (Alcubierre 1994, eq. 19).
/// - Natário: `−(v²/32π) [3 f′² c² + (f′ + ½ r f″)² s²]`, with `c = X/r`, `s = ρ/r`.
///
/// It is never positive. Both are `(θ² − θ_ij θ_ij)/16π`, the Hamiltonian constraint on a flat slice.
pub fn energy_density<S: Shape>(b: &Bubble<S>, d: &[f64; 3]) -> f64 {
    let r = norm(d);
    if r == 0.0 {
        return 0.0;
    }
    let (_, f1, f2) = b.shape.radial(r);
    let c2 = (d[0] / r) * (d[0] / r);
    let s2 = (d[1] / r) * (d[1] / r) + (d[2] / r) * (d[2] / r);
    let k = match b.flow {
        Flow::Alcubierre => f1 * f1 * s2,
        Flow::Natario => {
            let h = f1 + 0.5 * r * f2;
            3.0 * f1 * f1 * c2 + h * h * s2
        }
    };
    -b.v * b.v / (32.0 * PI) * k
}

/// `T_μν k^μ k^ν` for light along the flight axis, `k = n ± x̂` (`forward` for +), at `d` from the centre of
/// Alcubierre's bubble: `[−v² (∇⊥f)² ± v ∇⊥²f]/8π`, where `⊥` means the derivatives across the axis. NaN for
/// Natário's flow, where [`stress`] does it.
///
/// The two senses add up to `−v² (∇⊥f)²/4π`, so wherever `f` changes across the axis at least one of them is
/// negative, for any `v ≠ 0`: the null energy condition fails, and at small `v` it fails in proportion to `v`.
pub fn null_energy_axial<S: Shape>(b: &Bubble<S>, d: &[f64; 3], forward: bool) -> f64 {
    if b.flow != Flow::Alcubierre {
        return f64::NAN;
    }
    let r = norm(d);
    let (_, f1, f2) = b.shape.radial(r);
    if r == 0.0 {
        // f′/r → f″
        let s = if forward { 1.0 } else { -1.0 };
        return s * b.v * 2.0 * f2 / (8.0 * PI);
    }
    let s2 = (d[1] / r) * (d[1] / r) + (d[2] / r) * (d[2] / r);
    let lap = f2 * s2 + f1 / r * (2.0 - s2);
    let s = if forward { 1.0 } else { -1.0 };
    (-b.v * b.v * f1 * f1 * s2 + s * b.v * lap) / (8.0 * PI)
}

/// The Eulerian energy density added up over a slice, `∫ T_μν n^μ n^ν d³x`, a length (negative):
///
/// - Alcubierre: `−(v²/12) ∫ r² f′² dr`.
/// - Natário: `−(v²/12) ∫ r² f′² dr − (v²/48) ∫ r⁴ f″² dr`, so more, for the same profile.
///
/// It is not a mass seen from outside: the metric is exactly flat beyond the wall, so the mass there is zero. For
/// kilograms multiply by `c²/G` (1.3466 × 10²⁷ kg for each metre).
pub fn total_energy<S: Shape>(b: &Bubble<S>) -> f64 {
    let v2 = b.v * b.v;
    let a = v2 / 12.0 * b.shape.wall_integral();
    match b.flow {
        Flow::Alcubierre => -a,
        Flow::Natario => -a - v2 / 48.0 * b.shape.bend_integral(),
    }
}
