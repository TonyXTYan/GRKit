//! DOP853, the explicit Runge–Kutta pair of order 8(5,3) of Dormand and
//! Prince as published in Hairer, Nørsett & Wanner, *Solving Ordinary
//! Differential Equations I* (2nd ed.), II.10. Coefficients from the 30-digit
//! values, rounded to `f64`; the nonzero ones only, as `(stage, coefficient)`.
//! The order conditions are checked in the tests below.

pub(crate) type Row = &'static [(usize, f64)];

/// Stages, the last being `f` at the end of the step.
pub(crate) const STAGES: usize = 13;

/// Stages 2 to 13. The last row holds the weights of the order-8 solution.
#[rustfmt::skip]
pub(crate) const A: [Row; STAGES - 1] = [
    &[
        (0, 0.05260015195876773),
    ],
    &[
        (0, 0.0197250569845379), (1, 0.0591751709536137),
    ],
    &[
        (0, 0.02958758547680685), (2, 0.08876275643042054),
    ],
    &[
        (0, 0.2413651341592667), (2, -0.8845494793282861),
        (3, 0.924834003261792),
    ],
    &[
        (0, 0.037037037037037035), (3, 0.17082860872947386),
        (4, 0.12546768756682242),
    ],
    &[
        (0, 0.037109375), (3, 0.17025221101954405), (4, 0.06021653898045596),
        (5, -0.017578125),
    ],
    &[
        (0, 0.03709200011850479), (3, 0.17038392571223998),
        (4, 0.10726203044637328), (5, -0.015319437748624402),
        (6, 0.008273789163814023),
    ],
    &[
        (0, 0.6241109587160757), (3, -3.3608926294469414),
        (4, -0.868219346841726), (5, 27.59209969944671),
        (6, 20.154067550477894), (7, -43.48988418106996),
    ],
    &[
        (0, 0.47766253643826434), (3, -2.4881146199716677),
        (4, -0.590290826836843), (5, 21.230051448181193),
        (6, 15.279233632882423), (7, -33.28821096898486),
        (8, -0.020331201708508627),
    ],
    &[
        (0, -0.9371424300859873), (3, 5.186372428844064),
        (4, 1.0914373489967295), (5, -8.149787010746927),
        (6, -18.52006565999696), (7, 22.739487099350505),
        (8, 2.4936055526796523), (9, -3.0467644718982196),
    ],
    &[
        (0, 2.273310147516538), (3, -10.53449546673725),
        (4, -2.0008720582248625), (5, -17.9589318631188),
        (6, 27.94888452941996), (7, -2.8589982771350235),
        (8, -8.87285693353063), (9, 12.360567175794303),
        (10, 0.6433927460157636),
    ],
    &[
        (0, 0.054293734116568765), (5, 4.450312892752409),
        (6, 1.8915178993145003), (7, -5.801203960010585),
        (8, 0.3111643669578199), (9, -0.1521609496625161),
        (10, 0.20136540080403034), (11, 0.04471061572777259),
    ],
];

/// Weights of the order-8 solution minus the order-5 one.
#[rustfmt::skip]
pub(crate) const E5: Row = &[
    (0, 0.01312004499419488), (5, -1.2251564463762044),
    (6, -0.4957589496572502), (7, 1.6643771824549864),
    (8, -0.35032884874997366), (9, 0.3341791187130175),
    (10, 0.08192320648511571), (11, -0.022355307863886294),
];

/// The same against the order-3 one.
#[rustfmt::skip]
pub(crate) const E3: Row = &[
    (0, -0.18980075407240762), (5, 4.450312892752409),
    (6, 1.8915178993145003), (7, -5.801203960010585),
    (8, -0.42268232132379197), (9, -0.1521609496625161),
    (10, 0.20136540080403034), (11, 0.022651792198360825),
];

#[cfg(test)]
mod tests {
    use super::*;

    fn sum(row: Row, g: impl Fn(usize) -> f64) -> f64 {
        row.iter().map(|&(s, w)| w * g(s)).sum()
    }

    /// Quadrature conditions Σ b cᵏ = 1/(k + 1) and the nested ones
    /// Σ bᵢ cᵢʲ aᵢⱼ cⱼᵏ = 1/((k + 1)(j + k + 2)), up to order 8. The full set
    /// is tested by the measured order in `ode`.
    #[test]
    fn order_conditions() {
        let c: [f64; STAGES] =
            core::array::from_fn(|s| if s == 0 { 0.0 } else { sum(A[s - 1], |_| 1.0) });
        assert!((c[STAGES - 1] - 1.0).abs() < 1e-15);
        let b = A[STAGES - 2];
        let pow = |x: f64, k: i32| libm::pow(x, k as f64);
        for k in 0..8 {
            let q = sum(b, |s| pow(c[s], k));
            assert!((q - 1.0 / (k + 1) as f64).abs() < 1e-14, "k = {k}: {q}");
            for j in 0..7 - k.min(7) {
                let q = sum(b, |s| {
                    let inner = if s == 0 {
                        0.0
                    } else {
                        sum(A[s - 1], |i| pow(c[i], k))
                    };
                    pow(c[s], j) * inner
                });
                let want = 1.0 / ((k + 1) * (j + k + 2)) as f64;
                assert!((q - want).abs() < 1e-14, "j = {j}, k = {k}: {q}");
            }
        }
        // the embedded orders: E5 = b − b̂ is orthogonal to cᵏ for k < 5
        for (e, order) in [(E5, 5), (E3, 3)] {
            for k in 0..order {
                assert!(sum(e, |s| pow(c[s], k)).abs() < 1e-14, "{order}, k = {k}");
            }
            assert!(sum(e, |s| pow(c[s], order)).abs() > 1e-5, "{order}");
        }
    }
}
