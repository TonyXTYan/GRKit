//! The `f64` path, pinned to the bit. The hashes below were taken on commit 6e20781, before the metric code was
//! made generic over wide number types; any change in any bit of any `f64` (or `Dual<f64>`, `Jet4`) result shows
//! up here. Everything is IEEE arithmetic and pure-Rust `libm`, so the bits are the same on every platform.
//!
//! `ORB` alone was retaken on 23 Dec 2026, when `photon_orbit`, `isco` and `static_photon_sphere` went from bisection
//! to `grkit_num::root`: they moved by at most 2e-14, relative. With `circular::bisect` put back in those three calls
//! the old hash, 0x887ba225bdf0fe0d, returned, so nothing else `orbit_bits` covers has moved.

use grkit_metric::circular;
use grkit_metric::geodesic::{equatorial_deflection, trace};
use grkit_metric::kerr_schild::bl_to_ks;
use grkit_metric::metric::*;
use grkit_metric::ode::Options;
use grkit_metric::real::{seed, Dual};
use grkit_metric::*;

struct H(u64);
impl H {
    fn new() -> Self {
        H(0xcbf2_9ce4_8422_2325)
    }
    fn f(&mut self, x: f64) {
        // Signed zeros count; only NaN payloads are ignored.
        let b = if x.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            x.to_bits()
        };
        for y in b.to_le_bytes() {
            self.0 = (self.0 ^ y as u64).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    fn all<'a>(&mut self, xs: impl IntoIterator<Item = &'a f64>) {
        for x in xs {
            self.f(*x);
        }
    }
}

/// SplitMix64, mapped to `[lo, hi)`.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn u(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * ((self.next() >> 11) as f64 / (1u64 << 53) as f64)
    }
}

fn algebra<M: Metric>(h: &mut H, m: &M, x: &[f64; 4], p: &[f64; 4]) {
    let g: M4<f64> = m.components(x);
    let gi: M4<f64> = m.inverse_components(x);
    h.all(g.iter().flatten());
    h.all(gi.iter().flatten());
    h.f(det(&g));
    h.all(inverse(&g).iter().flatten());
    let k = (p[0].to_bits() % 4) as usize;
    let dd = seed(&seed(x, Some(1)), Some(k));
    let g2: M4<Dual<Dual<f64>>> = m.components(&dd);
    let i2: M4<Dual<Dual<f64>>> = m.inverse_components(&dd);
    for c in g2.iter().flatten().chain(i2.iter().flatten()) {
        h.all(&[c.v.v, c.v.d, c.d.v, c.d.d]);
    }
    let (gj, dj) = metric_jet(m, x);
    h.all(gj.iter().flatten());
    h.all(dj.iter().flatten().flatten());
    h.all(metric_derivatives(m, x).iter().flatten().flatten());
    h.all(christoffel(m, x).iter().flatten().flatten());
    h.all(riemann(m, x).iter().flatten().flatten().flatten());
    h.all(ricci(m, x).iter().flatten());
    h.f(kretschmann(m, x));
    h.f(norm_covector(m, x, p));
    h.all(&raise(m, x, p));
    h.all(&lower(m, x, p));
    for idx in 0..4 {
        for s in [1.0, -1.0] {
            h.all(&complete_momentum(m, x, p, idx, 0.0, s));
            h.all(&complete_momentum(m, x, p, idx, 1.0, s));
        }
    }
    let y = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    h.all(&geodesic_rhs(m, &y));
    h.all(&geodesic_rhs_jet(m, &y));
}

fn momentum(r: &mut Rng) -> [f64; 4] {
    [
        -r.u(0.5, 2.0),
        r.u(-2.0, 2.0),
        r.u(-2.0, 2.0),
        r.u(-5.0, 5.0),
    ]
}

fn special_points() -> Vec<[f64; 4]> {
    let e = core::f64::consts::FRAC_PI_2;
    vec![
        [0.0, 3.0, e, 0.0],
        [0.0, 2.0, 1.0, 0.0],
        [0.0, 1.0, 0.3, 0.0],
        [-0.0, 0.5, 2.0, -0.0],
        [0.0, 1.5, 0.0, 1.0],
        [7.0, 1e6, 1e-3, 1.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, -2.0, 1.0, 0.0],
        [0.0, 1.0 + 1e-9, 1.2, 0.5],
    ]
}

const HOLES: [(f64, f64, f64); 9] = [
    (1.0, 0.0, 0.0),
    (1.0, 0.9, 0.0),
    (1.0, -0.7, 0.4),
    (1.0, 0.3, -0.5),
    (1.0, -0.998, -0.01),
    (1.0, 1.0, 0.0),
    (2.5, 1.1, 0.6),
    (0.0, 0.5, 0.0),
    (10.0, 9.0, 0.0),
];

#[test]
fn boyer_lindquist_bits() {
    let mut h = H::new();
    let mut r = Rng(1);
    for (m, a, q) in HOLES {
        let k = KerrNewman::new(m, a, q);
        let mut pts = special_points();
        for _ in 0..60 {
            pts.push([
                r.u(-5.0, 5.0),
                r.u(0.1, 30.0),
                r.u(0.01, 3.13),
                r.u(-4.0, 4.0),
            ]);
        }
        for x in pts {
            let p = momentum(&mut r);
            algebra(&mut h, &k, &x, &p);
            h.f(k.carter(&x, &p));
            let c = Constants {
                e: -p[0],
                l: p[3],
                carter: r.u(-1.0, 9.0),
                mu2: 1.0,
            };
            let (rd, td) = (Dual::var(x[1]), Dual::var(x[2]));
            for z in [
                k.delta(rd),
                k.radial_potential(rd, &c),
                k.polar_potential(td, &c),
            ] {
                h.all(&[z.v, z.d]);
            }
            h.f(k.radial_potential(x[1], &c));
            h.f(k.polar_potential(x[2], &c));
            h.all(&k.mino_rhs(&[x[0], x[1], x[2], x[3], p[1], p[2]], &c));
            let (xk, j) = bl_to_ks(&k, &x);
            h.all(&xk);
            h.all(j.iter().flatten());
        }
        let (a, b) = k.horizons();
        h.all(&[a, b]);
    }
    assert_eq!(h.0, BL, "{:#x}", h.0);
}

#[test]
fn kerr_schild_bits() {
    let mut h = H::new();
    let mut r = Rng(2);
    for (m, a, q) in HOLES {
        let k = KerrSchild::new(m, a, q);
        for i in 0..60 {
            let s = if i < 20 { 1.0 } else { 20.0 };
            let x = [
                r.u(-5.0, 5.0),
                r.u(-s, s),
                r.u(-s, s),
                if i % 7 == 0 { 0.0 } else { r.u(-s, s) },
            ];
            let p = momentum(&mut r);
            algebra(&mut h, &k, &x, &p);
            h.f(KerrSchild::lz(&x, &p));
            let rr = k.radius(&seed(&x, Some(i % 4)));
            h.all(&[rr.v, rr.d]);
        }
    }
    assert_eq!(h.0, KS, "{:#x}", h.0);
}

#[test]
fn spherical_bits() {
    let mut h = H::new();
    let mut r = Rng(3);
    let mut pts = special_points();
    for _ in 0..60 {
        pts.push([
            r.u(-5.0, 5.0),
            r.u(-3.0, 30.0),
            r.u(0.01, 3.13),
            r.u(-4.0, 4.0),
        ]);
    }
    for x in &pts {
        let p = momentum(&mut r);
        for q in [0.0, 0.6, -0.6, 1.0] {
            algebra(&mut h, &ReissnerNordstrom::new(1.0, q), x, &p);
        }
        for l in [0.0, 3e-3, -0.1, 0.1] {
            algebra(&mut h, &Kottler::new(1.0, l), x, &p);
        }
        for b in [1.0, 1.3, -0.7] {
            algebra(&mut h, &EllisWormhole::new(b), x, &p);
        }
    }
    assert_eq!(h.0, SPH, "{:#x}", h.0);
}

#[test]
fn orbit_bits() {
    let mut h = H::new();
    for a in [0.0, 0.3, 0.9, 0.998] {
        let k = KerrNewman::kerr(1.0, a);
        let rp = k.horizons().0;
        for pro in [true, false] {
            for r in [2.0, 3.7, 6.0, 50.0] {
                h.f(circular::omega(&k, r, pro));
                h.f(circular::norm_n(&k, r, pro));
                let (e, l) = circular::energy_momentum(&k, r, pro);
                h.all(&[e, l]);
                h.f(circular::de_dr(&k, r, pro));
                h.f(circular::photon_impact(&k, r, pro));
            }
            let rph = circular::photon_orbit(&k, pro, rp * 1.0001, 10.0);
            h.f(rph);
            h.f(circular::isco(&k, pro, rph * 1.001, 20.0));
        }
    }
    h.f(circular::static_photon_sphere(
        &ReissnerNordstrom::new(1.0, 0.6),
        1.9,
        10.0,
    ));
    let k = KerrNewman::kerr(1.0, 0.9);
    let o = Options {
        rtol: 1e-11,
        ..Options::default()
    };
    let x = [0.0, 10.0, core::f64::consts::FRAC_PI_2, 0.0];
    let p = complete_momentum(&k, &x, &[-0.95, 0.0, 2.0, 2.5], 1, 1.0, 1.0);
    let car = |x: &[f64; 4], p: &[f64; 4]| k.carter(x, p);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let t = trace(&k, y0, 300.0, o, |_| None, Some(&car));
    h.all(&t.y);
    h.all(&[t.lambda, t.norm_drift, t.extra_drift]);
    for b in [-9.0, 8.0, 5.3] {
        let d = equatorial_deflection(&CofactorInverse(k), b, 1e4, 1.5, o);
        h.f(d.alpha);
        h.all(&d.trace.y);
    }
    let c = Constants {
        e: 0.95,
        l: 2.5,
        carter: 4.0,
        mu2: 1.0,
    };
    let m = k.integrate_mino(
        [0.0, 10.0, x[2], 0.0, 0.0, 2.0],
        &c,
        3.0,
        o,
        |_| None,
        |_, _| {},
    );
    h.all(&m.y);
    h.f(m.lambda);
    assert_eq!(h.0, ORB, "{:#x}", h.0);
}

/// Kerr–Newman with the default (cofactor) inverse, so the generic inverse is on an integrated path too.
struct CofactorInverse(KerrNewman);
impl Metric for CofactorInverse {
    const COORDS: [&'static str; 4] = KerrNewman::COORDS;
    const CHART: &'static str = KerrNewman::CHART;
    fn components<T: grkit_metric::real::Real>(&self, x: &[T; 4]) -> M4<T> {
        self.0.components(x)
    }
}

const BL: u64 = 0xecb2_9b5e_7fc8_ef20;
const KS: u64 = 0x8945_b761_d1c1_49fb;
const SPH: u64 = 0x1476_bbe3_a6d7_0452;
const ORB: u64 = 0x5dcd_ad14_6294_54ef;
