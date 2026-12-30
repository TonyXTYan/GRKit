//! The metric interface and everything that follows from a metric alone:
//! inverse, Christoffel symbols, Riemann and Ricci tensors, and the geodesic
//! Hamiltonian.
//!
//! Conventions: signature (−,+,+,+); geometrised units G = c = 1, so a mass,
//! a spin parameter a = J/M and a charge (Gaussian, Q² ≡ G Q²_SI/(4πε₀c⁴))
//! are lengths and Λ is a length⁻². Index 0 is the time coordinate. Each
//! metric names its coordinates in [`Metric::COORDS`].
//!
//! Derivatives are exact to rounding: a metric writes its components once,
//! generic over [`Real`], and evaluating them in [`Dual`] numbers gives
//! ∂_μ g_αβ (and in `Dual<Dual<T>>`, second derivatives for curvature).
//!
//! Everything here except the [`Jet4`] fast path runs in any [`Real`]. In a
//! certified ball each result encloses the exact value for the metric whose
//! parameters are exactly the stored `f64`s, at every point of the input
//! ball, provided the metric keeps the duties listed in [`crate::real`].

use crate::real::{seed, Dual, Jet4, Real};

/// A 4×4 matrix.
pub type M4<T> = [[T; 4]; 4];
/// A rank-3 array, `[a][b][c]`.
pub type T3<T> = [[[T; 4]; 4]; 4];

/// A spacetime metric in one coordinate chart.
pub trait Metric {
    /// Coordinate names, index 0 first, e.g. `["t", "r", "theta", "phi"]`.
    const COORDS: [&'static str; 4];
    /// Chart name, e.g. "Boyer-Lindquist".
    const CHART: &'static str;
    /// Covariant components g_μν at coordinates `x`. NaN outside the chart.
    /// Every metric in this crate gives true enclosures in a certified type
    /// (see [`crate::real`] for what that asks of an implementation); a
    /// metric that interpolates tables or branches on [`Real::val`] does not.
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T>;
    /// Contravariant components g^μν. The default inverts [`Metric::components`];
    /// a metric may override it with a closed form (tests check they agree).
    fn inverse_components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        inverse(&self.components(x))
    }
}

/// Determinant of a 4×4 matrix (Laplace expansion by 2×2 minors).
pub fn det<T: Real>(a: &M4<T>) -> T {
    let (s, c) = minors(a);
    s[0] * c[5] - s[1] * c[4] + s[2] * c[3] + s[3] * c[2] - s[4] * c[1] + s[5] * c[0]
}

fn minors<T: Real>(a: &M4<T>) -> ([T; 6], [T; 6]) {
    let s = [
        a[0][0] * a[1][1] - a[1][0] * a[0][1],
        a[0][0] * a[1][2] - a[1][0] * a[0][2],
        a[0][0] * a[1][3] - a[1][0] * a[0][3],
        a[0][1] * a[1][2] - a[1][1] * a[0][2],
        a[0][1] * a[1][3] - a[1][1] * a[0][3],
        a[0][2] * a[1][3] - a[1][2] * a[0][3],
    ];
    let c = [
        a[2][0] * a[3][1] - a[3][0] * a[2][1],
        a[2][0] * a[3][2] - a[3][0] * a[2][2],
        a[2][0] * a[3][3] - a[3][0] * a[2][3],
        a[2][1] * a[3][2] - a[3][1] * a[2][2],
        a[2][1] * a[3][3] - a[3][1] * a[2][3],
        a[2][2] * a[3][3] - a[3][2] * a[2][3],
    ];
    (s, c)
}

/// Inverse of a 4×4 matrix by cofactors (no pivoting, so it is generic over
/// [`Real`] and differentiable). NaN if singular.
pub fn inverse<T: Real>(a: &M4<T>) -> M4<T> {
    let (s, c) = minors(a);
    let d = s[0] * c[5] - s[1] * c[4] + s[2] * c[3] + s[3] * c[2] - s[4] * c[1] + s[5] * c[0];
    let r = T::cst(1.0) / d;
    [
        [
            (a[1][1] * c[5] - a[1][2] * c[4] + a[1][3] * c[3]) * r,
            (-a[0][1] * c[5] + a[0][2] * c[4] - a[0][3] * c[3]) * r,
            (a[3][1] * s[5] - a[3][2] * s[4] + a[3][3] * s[3]) * r,
            (-a[2][1] * s[5] + a[2][2] * s[4] - a[2][3] * s[3]) * r,
        ],
        [
            (-a[1][0] * c[5] + a[1][2] * c[2] - a[1][3] * c[1]) * r,
            (a[0][0] * c[5] - a[0][2] * c[2] + a[0][3] * c[1]) * r,
            (-a[3][0] * s[5] + a[3][2] * s[2] - a[3][3] * s[1]) * r,
            (a[2][0] * s[5] - a[2][2] * s[2] + a[2][3] * s[1]) * r,
        ],
        [
            (a[1][0] * c[4] - a[1][1] * c[2] + a[1][3] * c[0]) * r,
            (-a[0][0] * c[4] + a[0][1] * c[2] - a[0][3] * c[0]) * r,
            (a[3][0] * s[4] - a[3][1] * s[2] + a[3][3] * s[0]) * r,
            (-a[2][0] * s[4] + a[2][1] * s[2] - a[2][3] * s[0]) * r,
        ],
        [
            (-a[1][0] * c[3] + a[1][1] * c[1] - a[1][2] * c[0]) * r,
            (a[0][0] * c[3] - a[0][1] * c[1] + a[0][2] * c[0]) * r,
            (-a[3][0] * s[3] + a[3][1] * s[1] - a[3][2] * s[0]) * r,
            (a[2][0] * s[3] - a[2][1] * s[1] + a[2][2] * s[0]) * r,
        ],
    ]
}

/// ∂_μ g_αβ, returned as `[μ][α][β]`, exact to rounding (forward duals).
pub fn metric_derivatives<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> T3<T> {
    let mut out = [[[T::cst(0.0); 4]; 4]; 4];
    for (mu, slot) in out.iter_mut().enumerate() {
        let g: M4<Dual<T>> = m.components(&seed(x, Some(mu)));
        for a in 0..4 {
            for b in 0..4 {
                slot[a][b] = g[a][b].d;
            }
        }
    }
    out
}

/// Christoffel symbols of the second kind Γ^ρ_μν = ½ g^ρσ (∂_μ g_σν + ∂_ν g_σμ − ∂_σ g_μν),
/// returned as `[ρ][μ][ν]`.
pub fn christoffel<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> T3<T> {
    let gi = m.inverse_components(x);
    let dg = metric_derivatives(m, x);
    let half = T::cst(0.5);
    let mut low = [[[T::cst(0.0); 4]; 4]; 4]; // Γ_σμν
    for s in 0..4 {
        for mu in 0..4 {
            for nu in mu..4 {
                let v = half * (dg[mu][s][nu] + dg[nu][s][mu] - dg[s][mu][nu]);
                low[s][mu][nu] = v;
                low[s][nu][mu] = v;
            }
        }
    }
    let mut out = [[[T::cst(0.0); 4]; 4]; 4];
    for r in 0..4 {
        for mu in 0..4 {
            for nu in mu..4 {
                let mut acc = T::cst(0.0);
                for s in 0..4 {
                    acc = acc + gi[r][s] * low[s][mu][nu];
                }
                out[r][mu][nu] = acc;
                out[r][nu][mu] = acc;
            }
        }
    }
    out
}

/// Riemann tensor R^ρ_σμν = ∂_μ Γ^ρ_νσ − ∂_ν Γ^ρ_μσ + Γ^ρ_μλ Γ^λ_νσ − Γ^ρ_νλ Γ^λ_μσ,
/// as `[ρ][σ][μ][ν]`. Second derivatives come from nested duals.
pub fn riemann<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> [[M4<T>; 4]; 4] {
    let gam = christoffel(m, x);
    let mut dgam = [[[[T::cst(0.0); 4]; 4]; 4]; 4]; // [μ][ρ][a][b] = ∂_μ Γ^ρ_ab
    for (mu, slot) in dgam.iter_mut().enumerate() {
        let g: T3<Dual<T>> = christoffel(m, &seed(x, Some(mu)));
        for r in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    slot[r][a][b] = g[r][a][b].d;
                }
            }
        }
    }
    let mut out = [[[[T::cst(0.0); 4]; 4]; 4]; 4];
    for r in 0..4 {
        for s in 0..4 {
            for mu in 0..4 {
                for nu in 0..4 {
                    let mut v = dgam[mu][r][nu][s] - dgam[nu][r][mu][s];
                    for l in 0..4 {
                        v = v + (gam[r][mu][l] * gam[l][nu][s] - gam[r][nu][l] * gam[l][mu][s]);
                    }
                    out[r][s][mu][nu] = v;
                }
            }
        }
    }
    out
}

/// Ricci tensor R_σν = R^ρ_σρν.
pub fn ricci<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> M4<T> {
    let rm = riemann(m, x);
    let mut out = [[T::cst(0.0); 4]; 4];
    for s in 0..4 {
        for n in 0..4 {
            for r in 0..4 {
                out[s][n] = out[s][n] + rm[r][s][r][n];
            }
        }
    }
    out
}

/// Kretschmann scalar R_αβγδ R^αβγδ.
pub fn kretschmann<M: Metric, T: Real>(m: &M, x: &[T; 4]) -> T {
    let rm = riemann(m, x); // R^a_bcd
    let g: M4<T> = m.components(x);
    let gi: M4<T> = m.inverse_components(x);
    // lower first index: R_abcd ; raise last three: R^a^b^c^d via gi
    let mut low = [[[[T::cst(0.0); 4]; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut v = T::cst(0.0);
                    for e in 0..4 {
                        v = v + g[a][e] * rm[e][b][c][d];
                    }
                    low[a][b][c][d] = v;
                }
            }
        }
    }
    // R^a_bcd R_a^bcd = R^a_bcd g^bB g^cC g^dD R_aBCD
    let mut k = T::cst(0.0);
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let mut up = T::cst(0.0);
                    for bb in 0..4 {
                        if gi[b][bb].is_zero() {
                            continue;
                        }
                        for cc in 0..4 {
                            if gi[c][cc].is_zero() {
                                continue;
                            }
                            for dd in 0..4 {
                                up = up + gi[b][bb] * gi[c][cc] * gi[d][dd] * low[a][bb][cc][dd];
                            }
                        }
                    }
                    k = k + rm[a][b][c][d] * up;
                }
            }
        }
    }
    k
}

/// g^μν p_μ p_ν, which is −μ² for a body of rest mass μ and 0 for light.
pub fn norm_covector<M: Metric, T: Real>(m: &M, x: &[T; 4], p: &[T; 4]) -> T {
    let gi: M4<T> = m.inverse_components(x);
    let mut s = T::cst(0.0);
    for a in 0..4 {
        for b in 0..4 {
            s = s + gi[a][b] * p[a] * p[b];
        }
    }
    s
}

/// Raise an index: u^μ = g^μν p_ν.
pub fn raise<M: Metric, T: Real>(m: &M, x: &[T; 4], p: &[T; 4]) -> [T; 4] {
    let gi: M4<T> = m.inverse_components(x);
    let mut u = [T::cst(0.0); 4];
    for a in 0..4 {
        for b in 0..4 {
            u[a] = u[a] + gi[a][b] * p[b];
        }
    }
    u
}

/// Lower an index: p_μ = g_μν u^ν.
pub fn lower<M: Metric, T: Real>(m: &M, x: &[T; 4], u: &[T; 4]) -> [T; 4] {
    let g: M4<T> = m.components(x);
    let mut p = [T::cst(0.0); 4];
    for a in 0..4 {
        for b in 0..4 {
            p[a] = p[a] + g[a][b] * u[b];
        }
    }
    p
}

/// Solve g^μν p_μ p_ν = −μ² for the component `idx` of `p`, the others
/// given. `sign` picks the larger (> 0) or the smaller root for p_idx, which
/// is the root with that sign when the two differ in sign. If the quadratic
/// coefficient is exactly zero, either sign selects the unique linear root,
/// provided the linear coefficient is provably nonzero. NaN if the constraint
/// has no real root, is underdetermined, or a certified type cannot decide.
pub fn complete_momentum<M: Metric, T: Real>(
    m: &M,
    x: &[T; 4],
    p: &[T; 4],
    idx: usize,
    mu2: f64,
    sign: f64,
) -> [T; 4] {
    let gi: M4<T> = m.inverse_components(x);
    let a = gi[idx][idx];
    let mut b = T::cst(0.0);
    let mut c = T::cst(mu2);
    for i in 0..4 {
        if i == idx {
            continue;
        }
        b = b + T::cst(2.0) * gi[idx][i] * p[i];
        for j in 0..4 {
            if j != idx {
                c = c + gi[i][j] * p[i] * p[j];
            }
        }
    }
    if a.is_zero() {
        // A regular null coordinate (e.g. Kerr–Schild at the horizon) can
        // make the constraint linear. Only branch on an exact zero and
        // divide when the linear coefficient has a proven strict sign.
        let zero = T::cst(0.0);
        let mut out = *p;
        out[idx] = match (b.at_least(zero), (-b).at_least(zero)) {
            (Some(true), Some(false)) | (Some(false), Some(true)) => -c / b,
            _ => T::cst(f64::NAN),
        };
        return out;
    }
    let disc = b * b - T::cst(4.0) * a * c;
    let sq = disc.sqrt();
    // Two roots; the stable form avoids cancellation. Either sign of `sq`
    // gives both roots exactly, so an undecided sign of `b` costs only bits.
    let sb = if b.at_least(T::cst(0.0)) == Some(true) {
        sq
    } else {
        -sq
    };
    let q = T::cst(-0.5) * (b + sb);
    let r1 = q / a;
    let r2 = if q.is_zero() { r1 } else { c / q };
    let pick = match r1.at_least(r2) {
        Some(g) if g == (sign > 0.0) => r1,
        Some(_) => r2,
        None => T::cst(f64::NAN),
    };
    let mut out = *p;
    out[idx] = pick;
    out
}

/// Hamilton's equations for geodesics, H = ½ g^μν p_μ p_ν:
/// dx^μ/dλ = g^μν p_ν, dp_μ/dλ = −½ ∂_μ g^αβ p_α p_β = ½ (∂_μ g_αβ) u^α u^β.
/// `y = [x⁰..x³, p₀..p₃]`; λ is the affine parameter (proper time per unit
/// mass for a body, since H = −μ²/2).
pub fn geodesic_rhs<M: Metric, T: Real>(m: &M, y: &[T; 8]) -> [T; 8] {
    let x = [y[0], y[1], y[2], y[3]];
    let p = [y[4], y[5], y[6], y[7]];
    let u = raise(m, &x, &p);
    let dg = metric_derivatives(m, &x);
    let mut out = [T::cst(0.0); 8];
    out[..4].copy_from_slice(&u);
    for mu in 0..4 {
        let mut s = T::cst(0.0);
        for a in 0..4 {
            for b in 0..4 {
                s = s + dg[mu][a][b] * u[a] * u[b];
            }
        }
        out[4 + mu] = T::cst(0.5) * s;
    }
    out
}

/// The metric and all its first derivatives at `x` in one evaluation (four-lane forward mode, [`Jet4`]):
/// `(g_αβ, ∂_μ g_αβ as [μ][α][β])`. Bit for bit the same as [`Metric::components`] in `f64` and
/// [`metric_derivatives`], at about the cost of two `Dual` evaluations instead of one `f64` and four `Dual`.
pub fn metric_jet<M: Metric>(m: &M, x: &[f64; 4]) -> (M4<f64>, T3<f64>) {
    let xj = [
        Jet4::var(x[0], 0),
        Jet4::var(x[1], 1),
        Jet4::var(x[2], 2),
        Jet4::var(x[3], 3),
    ];
    let gj: M4<Jet4> = m.components(&xj);
    let mut g = [[0.0; 4]; 4];
    let mut dg = [[[0.0; 4]; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            g[a][b] = gj[a][b].v;
            for mu in 0..4 {
                dg[mu][a][b] = gj[a][b].d[mu];
            }
        }
    }
    (g, dg)
}

/// [`geodesic_rhs`] from one [`metric_jet`] evaluation instead of five metric evaluations. The inverse metric is
/// the cofactor inverse of `g`, which is what [`Metric::inverse_components`] returns unless a metric overrides it;
/// for such a metric this equals [`geodesic_rhs`] bit for bit (tested), otherwise to rounding.
pub fn geodesic_rhs_jet<M: Metric>(m: &M, y: &[f64; 8]) -> [f64; 8] {
    let x = [y[0], y[1], y[2], y[3]];
    let p = [y[4], y[5], y[6], y[7]];
    let (g, dg) = metric_jet(m, &x);
    let gi = inverse(&g);
    let mut u = [0.0; 4];
    for a in 0..4 {
        for b in 0..4 {
            u[a] += gi[a][b] * p[b];
        }
    }
    let mut out = [0.0; 8];
    out[..4].copy_from_slice(&u);
    for mu in 0..4 {
        let mut s = 0.0;
        for a in 0..4 {
            for b in 0..4 {
                s += dg[mu][a][b] * u[a] * u[b];
            }
        }
        out[4 + mu] = 0.5 * s;
    }
    out
}
