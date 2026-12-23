//! The metrics themselves: inverses, Kerr–Schild ↔ Boyer–Lindquist,
//! reductions between families, and the field equations (Ricci tensor
//! against the matter each spacetime is supposed to contain).

#![allow(clippy::needless_range_loop)]

mod common;
use common::rel;
use grkit_metric::kerr_schild::bl_to_ks;
use grkit_metric::metric::{det, inverse, kretschmann, ricci, Metric, M4};
use grkit_metric::real::{seed, Dual, Real};
use grkit_metric::*;

const PTS: [[f64; 4]; 4] = [
    [0.0, 3.0, 0.7, 0.2],
    [1.0, 2.2, 1.4, 2.0],
    [0.0, 10.0, 0.3, -1.0],
    [0.0, 50.0, 2.5, 4.0],
];

fn mixed(m: &impl Metric, x: &[f64; 4], r: &M4<f64>) -> M4<f64> {
    let gi: M4<f64> = m.inverse_components(x);
    let mut o = [[0.0; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                o[a][b] += gi[a][c] * r[c][b];
            }
        }
    }
    o
}

fn max_abs(m: &M4<f64>) -> f64 {
    m.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()))
}

#[test]
fn kerr_newman_closed_form_inverse_matches_cofactor_inverse() {
    let h = KerrNewman::new(1.0, 0.7, 0.4);
    for x in PTS {
        let gi: M4<f64> = h.inverse_components(&x);
        let gn = inverse(&h.components(&x));
        for a in 0..4 {
            for b in 0..4 {
                assert!(
                    (gi[a][b] - gn[a][b]).abs() <= 1e-13 * gi[a][b].abs().max(1.0),
                    "{a}{b} {x:?}"
                );
            }
        }
    }
}

#[test]
fn kerr_schild_is_unimodular_and_its_inverse_is_exact() {
    let h = KerrSchild::new(1.0, 0.9, 0.3);
    for x in [
        [0.0, 3.0, -1.0, 2.0],
        [0.0, 0.4, 0.2, 0.3],
        [5.0, -20.0, 7.0, -3.0],
    ] {
        let g: M4<f64> = h.components(&x);
        assert!((det(&g) + 1.0).abs() < 1e-12, "det {}", det(&g));
        let gi = inverse(&g);
        for i in 0..4 {
            for j in 0..4 {
                let s: f64 = (0..4).map(|k| g[i][k] * gi[k][j]).sum();
                assert!((s - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12);
            }
        }
    }
}

/// Pull g_KS back through the coordinate map: Jᵀ g_KS J must equal g_BL.
#[test]
fn kerr_schild_pulls_back_to_boyer_lindquist() {
    for (a, q) in [(0.9, 0.0), (0.5, 0.6), (0.0, 0.0)] {
        let bl = KerrNewman::new(1.0, a, q);
        let ks = KerrSchild::new(1.0, a, q);
        for xb in PTS {
            let (xk, j) = bl_to_ks(&bl, &xb);
            assert!((ks.radius(&xk) - xb[1]).abs() < 1e-13 * xb[1]);
            let gk: M4<f64> = ks.components(&xk);
            let gb: M4<f64> = bl.components(&xb);
            for m in 0..4 {
                for n in 0..4 {
                    let mut s = 0.0;
                    for p in 0..4 {
                        for r in 0..4 {
                            s += j[p][m] * gk[p][r] * j[r][n];
                        }
                    }
                    assert!(
                        (s - gb[m][n]).abs() < 1e-11 * gb[m][n].abs().max(1.0),
                        "a={a} q={q} {m}{n}: {s} vs {}",
                        gb[m][n]
                    );
                }
            }
        }
    }
}

/// Kerr at a = 0, Kerr–Newman at a = 0 and Kottler at Λ = 0 are all
/// Schwarzschild (written three different ways); Kerr–Newman at a = 0 is
/// Reissner–Nordström.
#[test]
fn family_reductions_are_exact() {
    for x in PTS {
        let s1: M4<f64> = KerrNewman::kerr(1.0, 0.0).components(&x);
        let s2: M4<f64> = Kottler::new(1.0, 0.0).components(&x);
        let s3: M4<f64> = ReissnerNordstrom::new(1.0, 0.0).components(&x);
        let r1: M4<f64> = KerrNewman::new(1.0, 0.0, 0.6).components(&x);
        let r2: M4<f64> = ReissnerNordstrom::new(1.0, 0.6).components(&x);
        for i in 0..4 {
            for j in 0..4 {
                assert!((s1[i][j] - s2[i][j]).abs() <= 1e-15 * s2[i][j].abs().max(1.0));
                assert!((s1[i][j] - s3[i][j]).abs() <= 1e-15 * s3[i][j].abs().max(1.0));
                assert!((r1[i][j] - r2[i][j]).abs() <= 1e-15 * r2[i][j].abs().max(1.0));
            }
        }
    }
}

#[test]
fn kerr_is_ricci_flat_in_both_charts() {
    let bl = KerrNewman::kerr(1.0, 0.9);
    for x in PTS {
        let r = ricci(&bl, &x);
        assert!(max_abs(&r) < 1e-11, "BL {x:?}: {}", max_abs(&r));
    }
    let ks = KerrSchild::kerr(1.0, 0.9);
    for x in [
        [0.0, 3.0, -1.0, 2.0],
        [0.0, 0.5, 0.2, 0.3],
        [0.0, -6.0, 4.0, -1.0],
    ] {
        let r = ricci(&ks, &x);
        assert!(max_abs(&r) < 1e-10, "KS {x:?}: {}", max_abs(&r));
    }
}

/// Kretschmann scalar of Kerr (Henry 2000):
/// K = 48M²(r² − a²cos²θ)(Σ² − 16 r² a² cos²θ)/Σ⁶; Schwarzschild 48M²/r⁶.
#[test]
fn kerr_kretschmann_matches_closed_form() {
    for a in [0.0, 0.6, 0.99] {
        let h = KerrNewman::kerr(1.0, a);
        for x in PTS {
            let (r, c) = (x[1], x[2].cos());
            let sig = r * r + a * a * c * c;
            let k = 48.0 * (r * r - a * a * c * c) * (sig * sig - 16.0 * r * r * a * a * c * c)
                / sig.powi(6);
            let got = kretschmann(&h, &x);
            assert!(
                (got - k).abs() < 1e-11 * k.abs().max(1e-6),
                "a={a} {x:?}: {got} vs {k}"
            );
        }
    }
}

/// Reissner–Nordström: R^t_t = R^r_r = −Q²/r⁴, R^θ_θ = R^φ_φ = +Q²/r⁴
/// (Maxwell stress of a point charge, 8πT^μ_ν), and
/// K = (48M²r² − 96MQ²r + 56Q⁴)/r⁸.
#[test]
fn reissner_nordstrom_field_equations() {
    let h = ReissnerNordstrom::new(1.0, 0.7);
    for x in PTS {
        let r = x[1];
        let mx = mixed(&h, &x, &ricci(&h, &x));
        let e = 0.49 / r.powi(4);
        let want = [-e, -e, e, e];
        for i in 0..4 {
            assert!(
                (mx[i][i] - want[i]).abs() < 1e-12,
                "{i}: {} vs {}",
                mx[i][i],
                want[i]
            );
        }
        let k = (48.0 * r * r - 96.0 * 0.49 * r + 56.0 * 0.49 * 0.49) / r.powi(8);
        assert!(rel(kretschmann(&h, &x), k) < 1e-11);
    }
}

/// Kerr–Newman: R_μν = 2(F_μα F_ν^α − ¼ g_μν F_αβ F^αβ) for the potential
/// A = −(Qr/Σ)(dt − a sin²θ dφ) (Misner, Thorne & Wheeler eq. 33.5).
/// F = dA is computed here by duals, independently of the metric code.
#[test]
fn kerr_newman_ricci_is_maxwell_stress() {
    let (m, a, q) = (1.0, 0.6, 0.5);
    let h = KerrNewman::new(m, a, q);
    fn pot<T: Real>(x: &[T; 4], a: f64, q: f64) -> [T; 4] {
        let (r, th) = (x[1], x[2]);
        let s = th.sin();
        let sig = r * r + T::cst(a * a) * th.cos() * th.cos();
        let f = -(T::cst(q) * r / sig);
        [f, T::cst(0.0), T::cst(0.0), -(f * T::cst(a) * s * s)]
    }
    for x in PTS {
        let mut da = [[0.0; 4]; 4]; // da[mu][nu] = ∂_mu A_nu
        for (mu, row) in da.iter_mut().enumerate() {
            let av: [Dual<f64>; 4] = pot(&seed(&x, Some(mu)), a, q);
            for nu in 0..4 {
                row[nu] = av[nu].d;
            }
        }
        let mut f = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                f[i][j] = da[i][j] - da[j][i];
            }
        }
        let g: M4<f64> = h.components(&x);
        let gi: M4<f64> = h.inverse_components(&x);
        let mut fu = [[0.0; 4]; 4]; // F_mu^alpha
        for i in 0..4 {
            for al in 0..4 {
                fu[i][al] = (0..4).map(|b| f[i][b] * gi[b][al]).sum();
            }
        }
        // F² = F_ab F^ab = F_a^b F^a_b
        let mut fsq = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                let mut fup = 0.0; // F^ij
                for k in 0..4 {
                    fup += gi[i][k] * fu[k][j];
                }
                fsq += f[i][j] * fup;
            }
        }
        let ric = ricci(&h, &x);
        for i in 0..4 {
            for j in 0..4 {
                let ff: f64 = (0..4).map(|al| f[i][al] * fu[j][al]).sum();
                let want = 2.0 * (ff - 0.25 * g[i][j] * fsq);
                assert!(
                    (ric[i][j] - want).abs() < 1e-11 * want.abs().max(1e-3),
                    "{x:?} {i}{j}: {} vs {want}",
                    ric[i][j]
                );
            }
        }
        // traceless, as Maxwell's stress must be
        let tr: f64 = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| gi[i][j] * ric[i][j])
            .sum();
        assert!(tr.abs() < 1e-12);
    }
}

#[test]
fn kottler_is_einstein_space() {
    let h = Kottler::new(1.0, 3e-3);
    for x in PTS {
        let r = ricci(&h, &x);
        let g: M4<f64> = h.components(&x);
        for i in 0..4 {
            for j in 0..4 {
                assert!((r[i][j] - 3e-3 * g[i][j]).abs() < 1e-12 * g[i][j].abs().max(1.0));
            }
        }
    }
}

/// Ellis wormhole: R_ll = −2b₀²/(l² + b₀²)², all else zero; so for any
/// radial null vector k, R_μν k^μ k^ν < 0: the null energy condition fails
/// (the exotic matter Morris & Thorne showed a traversable throat needs).
#[test]
fn ellis_needs_exotic_matter() {
    let h = EllisWormhole::new(1.3);
    for x in [
        [0.0, 0.0, 1.0, 0.0],
        [0.0, -2.0, 0.4, 1.0],
        [0.0, 5.0, 2.0, 3.0],
    ] {
        let r = ricci(&h, &x);
        let l = x[1];
        let want = -2.0 * 1.69 / (l * l + 1.69).powi(2);
        for i in 0..4 {
            for j in 0..4 {
                let w = if i == 1 && j == 1 { want } else { 0.0 };
                assert!((r[i][j] - w).abs() < 1e-13, "{i}{j} {}", r[i][j]);
            }
        }
        // k = (1, 1, 0, 0) is null; R_tt + R_ll < 0
        assert!(r[0][0] + r[1][1] < 0.0);
    }
}
