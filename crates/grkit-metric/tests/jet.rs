//! `Jet4` (four-lane forward mode) against one `f64` and four `Dual` evaluations: bit for bit.

use grkit_metric::metric::{
    geodesic_rhs, geodesic_rhs_jet, metric_derivatives, metric_jet, Metric, M4,
};
use grkit_metric::real::{Jet4, Real};
use grkit_metric::{KerrNewman, KerrSchild};

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

/// A metric with the default (cofactor) inverse, which is what `geodesic_rhs_jet` assumes.
struct Plain<'a, M>(&'a M);
impl<M: Metric> Metric for Plain<'_, M> {
    const COORDS: [&'static str; 4] = M::COORDS;
    const CHART: &'static str = M::CHART;
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        self.0.components(x)
    }
}

fn check<M: Metric>(m: &M, x: [f64; 4], p: [f64; 4]) {
    let g: M4<f64> = m.components(&x);
    let dg = metric_derivatives(m, &x);
    let (gj, dgj) = metric_jet(m, &x);
    for a in 0..4 {
        for b in 0..4 {
            assert!(same(g[a][b], gj[a][b]), "g[{a}][{b}] at {x:?}");
            for mu in 0..4 {
                assert!(
                    same(dg[mu][a][b], dgj[mu][a][b]),
                    "dg[{mu}][{a}][{b}] at {x:?}"
                );
            }
        }
    }
    let y = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let pm = Plain(m);
    let (r1, r2) = (geodesic_rhs(&pm, &y), geodesic_rhs_jet(&pm, &y));
    for i in 0..8 {
        assert!(
            same(r1[i], r2[i]),
            "rhs[{i}] at {x:?}: {} vs {}",
            r1[i],
            r2[i]
        );
    }
}

#[test]
fn jet_matches_f64_and_duals_bit_for_bit() {
    let ks = KerrSchild {
        m: 1.0,
        a: 0.9,
        q: 0.0,
    };
    let bl = KerrNewman {
        m: 1.0,
        a: 0.7,
        q: 0.2,
    };
    let mut s = 0x9e3779b97f4a7c15u64;
    let mut rnd = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..2000 {
        let x = [
            100.0 * rnd() - 50.0,
            30.0 * rnd() - 15.0,
            30.0 * rnd() - 15.0,
            30.0 * rnd() - 15.0,
        ];
        let p = [-1.0, rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
        check(&ks, x, p);
        let xb = [x[0], 2.5 + 20.0 * rnd(), 0.05 + 3.0 * rnd(), 6.0 * rnd()];
        check(&bl, xb, p);
    }
}

#[test]
fn sin_cos_shares_bits_with_sin_and_cos() {
    for k in 0..10_000 {
        let v = (k as f64 - 5000.0) * 0.37 + 1e-3;
        let j = Jet4 {
            v,
            d: [1.0, -2.0, 0.0, 0.5],
        };
        let (s, c) = j.sin_cos();
        assert_eq!(s, j.sin());
        assert_eq!(c, j.cos());
        assert_eq!(Real::sin_cos(v), (Real::sin(v), Real::cos(v)));
    }
}
