//! The renderer's fast paths are the same arithmetic: `locate` finds the interval that the binary search found,
//! and a superposed binary on tabulated orbits gives the same bits in `Jet4` as in `f64` and four `Dual`s.

use grkit_methods::binary::{locate, Hole, SuperposedKerrSchild, Worldline};
use grkit_metric::metric::{
    geodesic_rhs, geodesic_rhs_jet, metric_derivatives, metric_jet, Metric, M4,
};

fn reference_interval(xs: &[f64], xv: f64) -> Option<usize> {
    let n = xs.len();
    if n < 2 || !(xv >= xs[0] && xv <= xs[n - 1]) {
        return None;
    }
    Some(xs.partition_point(|&v| v <= xv).clamp(1, n - 1) - 1)
}

#[test]
fn locate_matches_binary_search() {
    let even: Vec<f64> = (0..3001).map(|k| 1400.0 + 0.5 * k as f64).collect();
    let uneven: Vec<f64> = (0..500)
        .map(|k| {
            let u = k as f64 / 499.0;
            3000.0 + 800.0 * u * u * u
        })
        .collect();
    for xs in [&even, &uneven] {
        let (a, b) = (xs[0], xs[xs.len() - 1]);
        let mut probes: Vec<f64> = xs.clone();
        for k in 0..20_000 {
            probes.push(a - 1.0 + (b - a + 2.0) * (k as f64 + 0.37) / 20_000.0);
        }
        probes.extend([a, b, f64::NAN, f64::INFINITY, -f64::INFINITY]);
        for &x in &probes {
            assert_eq!(locate(xs, x), reference_interval(xs, x), "x = {x}");
        }
    }
}

#[test]
fn superposed_tabulated_binary_jet_is_bit_identical() {
    let ts: Vec<f64> = (0..801).map(|k| 0.5 * k as f64).collect();
    let r: Vec<f64> = ts.iter().map(|t| 12.0 - 0.01 * t).collect();
    let phi: Vec<f64> = ts.iter().map(|t| 0.05 * t + 1e-4 * t * t).collect();
    let m = SuperposedKerrSchild::new(vec![
        Hole {
            m: 0.6,
            a: 0.3,
            path: Worldline::table(ts.clone(), r.clone(), phi.clone(), -0.4),
        },
        Hole {
            m: 0.4,
            a: -0.2,
            path: Worldline::table(ts.clone(), r, phi, 0.6),
        },
    ]);
    let mut s = 0x2545f4914f6cdd1du64;
    let mut rnd = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..3000 {
        let x = [
            1.0 + 398.0 * rnd(),
            40.0 * rnd() - 20.0,
            40.0 * rnd() - 20.0,
            10.0 * rnd() - 5.0,
        ];
        let g: M4<f64> = m.components(&x);
        let dg = metric_derivatives(&m, &x);
        let (gj, dgj) = metric_jet(&m, &x);
        for a in 0..4 {
            for b in 0..4 {
                assert_eq!(g[a][b].to_bits(), gj[a][b].to_bits());
                for mu in 0..4 {
                    assert_eq!(dg[mu][a][b].to_bits(), dgj[mu][a][b].to_bits());
                }
            }
        }
        let y = [
            x[0],
            x[1],
            x[2],
            x[3],
            -1.0,
            rnd() - 0.5,
            rnd() - 0.5,
            rnd() - 0.5,
        ];
        let (r1, r2) = (geodesic_rhs(&m, &y), geodesic_rhs_jet(&m, &y));
        for i in 0..8 {
            assert_eq!(r1[i].to_bits(), r2[i].to_bits());
        }
    }
}
