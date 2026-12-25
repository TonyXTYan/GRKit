//! The metric, the matter it needs, and the free fallers in it, against closed forms and each other.

// Index loops mirror the tensor notation.
#![allow(clippy::needless_range_loop)]

use core::f64::consts::PI;
use grkit_metric::geodesic::trace;
use grkit_metric::metric::{christoffel, det, kretschmann, lower, riemann, Metric};
use grkit_metric::ode::{Options, Stop};
use grkit_metric::real::{Dual, Real};
use grkit_num::integrate;
use grkit_prec::{Ball, BigF, Scalar};
use grkit_warp::light::dust_drag;
use grkit_warp::matter::{
    einstein, energy_density, expansion, null_energy_axial, strain, stress, total_energy,
};
use grkit_warp::{Bubble, Comoving, Flow, Lab, Shape, Tanh, Wall};
use srkit_core::systems::{Charge, Dim, UnitSystem};

const TANH: Tanh = Tanh {
    radius: 1.0,
    sigma: 4.0,
};

fn wall() -> Wall {
    Wall::new(1.0, 1.5)
}

/// Points on shells of radius `r`, off every plane of symmetry, plus the axis and the equator.
fn shell(r: f64) -> Vec<[f64; 3]> {
    let mut v = vec![[r, 0.0, 0.0], [-r, 0.0, 0.0], [0.0, r, 0.0]];
    for k in 0..7 {
        let c = -0.9 + 0.3 * k as f64 + 0.013;
        let s = (1.0 - c * c).sqrt();
        let ph = 0.7 + 1.9 * k as f64;
        v.push([r * c, r * s * ph.cos(), r * s * ph.sin()]);
    }
    v
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} against {b}");
}

#[test]
fn tanh_profile_is_alcubierres() {
    for (r0, s) in [(1.0, 4.0), (2.0, 0.3), (100.0, 1.0), (1.0, 250.0)] {
        let shape = Tanh::new(r0, s);
        let t = |x: f64| x.tanh();
        for k in 0..60 {
            let r = r0 * 0.04 * k as f64;
            let want = (t(s * (r + r0)) - t(s * (r - r0))) / (2.0 * t(s * r0));
            let sech2 = |x: f64| 1.0 / x.cosh() / x.cosh();
            let slope = s * (sech2(s * (r + r0)) - sech2(s * (r - r0))) / (2.0 * t(s * r0));
            let (f, f1, f2) = shape.radial(r);
            let eps = 4e-16 * (1.0 + s * r) * 4.0;
            close(f, want, eps, "f");
            close(f1, slope, eps * s * 4.0, "f'");
            // f'' by differencing the textbook f'
            if s * r0 < 10.0 {
                let h = 1e-5 / s;
                let g =
                    |r: f64| s * (sech2(s * (r + r0)) - sech2(s * (r - r0))) / (2.0 * t(s * r0));
                close(f2, (g(r + h) - g(r - h)) / (2.0 * h), 1e-8 * s * s, "f''");
            }
        }
        // the far tail, 4 cosh²(σR) e^{−2σr}, goes to zero without NaN
        let r = r0 + 30.0 / s;
        let tail = 4.0 * ((s * r0).cosh() * (-s * r).exp()).powi(2);
        close(
            shape.radial(r).0 / tail,
            1.0,
            1e-12 * (1.0 + s * r0),
            "tail",
        );
        let (f, f1, f2) = shape.radial(1e6 * r0);
        assert!(f == 0.0 && f1 == 0.0 && f2 == 0.0);
    }
    assert!(Tanh::new(1.0, 301.0).radial(0.5).0.is_nan());
    assert!(Tanh::new(-1.0, 3.0).radial(0.5).0.is_nan());
}

#[test]
fn wall_profile_is_smooth_enough() {
    let w = wall();
    // f' = −140 q³(1−q)³/w, and f'' from it
    for k in 0..=50 {
        let q = k as f64 / 50.0;
        let r = 1.5 - 0.5 * q;
        let (_, f1, f2) = w.radial(r);
        let p = q * (1.0 - q);
        close(f1, -140.0 * p.powi(3) / 0.5, 1e-12, "f'");
        close(f2, 420.0 * p * p * (1.0 - 2.0 * q) / 0.25, 1e-10, "f''");
    }
    // three derivatives vanish at both ends: f ~ 35 q⁴
    let q: f64 = 1e-3;
    close(
        w.radial(1.5 - 0.5 * q).0 / (35.0 * q.powi(4)),
        1.0,
        3e-3,
        "outer end",
    );
    close(
        (1.0 - w.radial(1.0 + 0.5 * q).0) / (35.0 * q.powi(4)),
        1.0,
        3e-3,
        "inner end",
    );
    assert_eq!(w.radial(1.0), (1.0, 0.0, 0.0));
    assert_eq!(w.radial(1.5), (0.0, 0.0, 0.0));
    assert!(Wall::new(1.0, 0.5).radial(0.2).0.is_nan());
    assert!(Wall::new(1.0, 0.5).radial(9.0).0.is_nan());
}

/// The wall's profile and metric in certified balls contain the wide-float value; at an end of the wall, where the
/// ball cannot tell the sides apart, NaN. The tanh profile in `BigF` agrees with exponentials to 150 digits.
#[test]
fn wide_types() {
    type B = Ball<4>;
    let b = Bubble::natario(1.7, wall());
    let m = Comoving(b);
    let at = |x: [f64; 4]| x.map(Ball::<4>::from_f64);
    for d in shell(1.2) {
        let g = einstein(&m, &at([0.0, d[0], d[1], d[2]]));
        let h = einstein(&m, &[0.0, d[0], d[1], d[2]].map(Ball::<16>::from_f64));
        for (p, q) in g.concat().iter().zip(h.concat()) {
            assert!(
                !p.nan && p.radius_f64() < 1e-25,
                "radius {}",
                p.radius_f64()
            );
            let e = Scalar::sub(&p.to_ref(), &q.mid_ball());
            assert!(e.to_f64().abs() <= p.radius_f64() * 1.000001 + 1e-130);
        }
    }
    // a point known only to 1e-9, across the end of the wall
    let fuzzy = B::from_f64(1.0).inflate_mag(&grkit_prec::mag::Mag::from_f64_up(1e-9));
    assert!(wall().f(fuzzy).nan);
    assert!(!wall().f(B::from_f64(0.9)).nan);

    // f = (1 + cosh 2σR)/(cosh 2σr + cosh 2σR), at radii whose squares are exact
    type W = Ball<16>;
    let cosh2 = |x: f64| {
        let y = W::from_f64(x).exp_b();
        Scalar::add(&y, &Scalar::div(&W::from_f64(1.0), &y))
    };
    for r in [0.0, 0.25, 1.0, 1.75, 9.0] {
        let f = TANH.f(BigF::<16>::from_f64(r * r)).to_ref();
        let (c, d) = (cosh2(8.0 * r), cosh2(8.0));
        let want = Scalar::div(&Scalar::add(&W::from_f64(2.0), &d), &Scalar::add(&c, &d));
        let e = Scalar::div(&Scalar::sub(&f, &want), &want);
        assert!(e.to_f64().abs() < 1e-150, "r = {r}: {}", e.to_f64());
    }
}

#[test]
fn metric_algebra_and_the_two_charts() {
    for v in [0.4, 1.0, 3.0] {
        for b in [Bubble::alcubierre(v, TANH), Bubble::natario(v, TANH)] {
            let (lab, com) = (Lab(b), Comoving(b));
            let t = 0.75;
            for d in shell(0.9) {
                let xc = [t, d[0], d[1], d[2]];
                let xl = [t, d[0] + v * t, d[1], d[2]];
                let (g, h) = (com.components(&xc), com.inverse_components(&xc));
                close(det(&g), -1.0, 1e-13, "det g");
                for i in 0..4 {
                    for j in 0..4 {
                        let s: f64 = (0..4).map(|k| h[i][k] * g[k][j]).sum();
                        close(s, if i == j { 1.0 } else { 0.0 }, 1e-13, "g⁻¹g");
                    }
                }
                // X = x − vt: tensors agree once a t index of the co-moving chart is ∂_t + v ∂_x of the lab's
                let push = |g: &[[f64; 4]; 4]| {
                    let mut o = *g;
                    for j in 0..4 {
                        o[0][j] += v * g[1][j];
                    }
                    let c = o;
                    for i in 0..4 {
                        o[i][0] += v * c[i][1];
                    }
                    o
                };
                let (gl, el, ec) = (
                    push(&lab.components(&xl)),
                    push(&einstein(&lab, &xl)),
                    einstein(&com, &xc),
                );
                for i in 0..4 {
                    for j in 0..4 {
                        close(gl[i][j], g[i][j], 1e-13, "lab g");
                        close(el[i][j], ec[i][j], 1e-9 * (1.0 + v * v), "lab G");
                    }
                }
            }
        }
    }
}

#[test]
fn matter_closed_forms_equal_the_einstein_tensor() {
    fn check<S: Shape>(shape: S, r: f64) {
        for v in [0.3, 1.0, 2.5] {
            for b in [Bubble::alcubierre(v, shape), Bubble::natario(v, shape)] {
                let m = Comoving(b);
                for d in shell(r) {
                    let x = [0.0, d[0], d[1], d[2]];
                    let w = m.wind(&d);
                    let n = [1.0, w[0], w[1], w[2]];
                    let rho = energy_density(&b, &d);
                    let scale = 1e-11 * (1.0 + v * v) * 100.0;
                    close(stress(&m, &x, &n, &n), rho, scale, "energy density");
                    assert!(rho <= 0.0);
                    // Hamiltonian constraint on a flat slice, a third route
                    let k = strain(&b, &d);
                    let th = k[0][0] + k[1][1] + k[2][2];
                    let k2: f64 = k.concat().iter().map(|e| e * e).sum();
                    close(
                        (th * th - k2) / (16.0 * PI),
                        rho,
                        1e-12 * (1.0 + k2),
                        "constraint",
                    );
                    close(expansion(&b, &d), th, 1e-12 * (1.0 + v) * 10.0, "expansion");
                    if b.flow == Flow::Alcubierre {
                        let mut both = 0.0;
                        for fwd in [true, false] {
                            let mut k = n;
                            k[1] += if fwd { 1.0 } else { -1.0 };
                            let e = null_energy_axial(&b, &d, fwd);
                            close(stress(&m, &x, &k, &k), e, scale, "null energy");
                            both += e;
                        }
                        assert!(both <= 1e-15);
                    } else {
                        assert!(null_energy_axial(&b, &d, true).is_nan());
                    }
                }
            }
        }
    }
    for r in [1.05, 1.25, 1.44] {
        check(wall(), r);
    }
    for r in [0.4, 1.0, 1.3] {
        check(TANH, r);
    }
    // nothing at all inside and outside a wall of finite thickness
    let m = Comoving(Bubble::natario(3.0, wall()));
    for r in [0.0, 0.5, 0.99, 1.51, 40.0] {
        for d in shell(r) {
            let rm = riemann::<_, f64>(&m, &[0.0, d[0], d[1], d[2]]);
            assert!(rm.concat().concat().concat().iter().all(|c| *c == 0.0));
        }
    }
}

/// The centre value of the null energy, where the formula has a limit.
#[test]
fn null_energy_at_the_centre() {
    let b = Bubble::alcubierre(0.7, Tanh::new(1.0, 1.0));
    let (at, near) = ([0.0; 3], [1e-5, 1e-5, 0.0]);
    for fwd in [true, false] {
        close(
            null_energy_axial(&b, &at, fwd),
            null_energy_axial(&b, &near, fwd),
            1e-9,
            "limit",
        );
    }
    assert!(null_energy_axial(&b, &at, true).abs() > 1e-3);
}

/// ∫ρ d³x over the slice from the Einstein tensor, by quadrature in r and in angle, against the radial formula.
#[test]
fn total_energy_from_the_einstein_tensor() {
    let v = 1.3;
    for b in [Bubble::alcubierre(v, wall()), Bubble::natario(v, wall())] {
        let m = Comoving(b);
        let rho = |r: f64, c: f64| {
            let d = [r * c, r * (1.0 - c * c).sqrt(), 0.0];
            let w = m.wind(&d);
            let n = [1.0, w[0], w[1], w[2]];
            stress(&m, &[0.0, d[0], d[1], d[2]], &n, &n)
        };
        let shellwise = |r: f64| 2.0 * PI * r * r * integrate(|c| rho(r, c), -1.0, 1.0, 1e-11).0;
        let e = integrate(shellwise, 1.0, 1.5, 1e-10).0;
        close(e / total_energy(&b), 1.0, 1e-9, "total energy");
    }
    // Wall's closed form against the quadrature every shape has
    #[derive(Clone, Copy)]
    struct Plain(Wall);
    impl Shape for Plain {
        fn f<T: Real>(&self, u: T) -> T {
            self.0.f(u)
        }
        fn outer(&self) -> f64 {
            self.0.outer()
        }
        fn inner(&self) -> f64 {
            self.0.inner()
        }
        fn thickness(&self) -> f64 {
            self.0.thickness()
        }
        fn breaks(&self) -> [f64; 3] {
            self.0.breaks()
        }
    }
    for w in [wall(), Wall::new(100.0, 101.0), Wall::new(0.1, 5.0)] {
        close(
            Plain(w).wall_integral() / w.wall_integral(),
            1.0,
            1e-12,
            "closed form",
        );
    }
    // tanh: (σ/3)(R² + (π² − 6)/(12σ²)) up to terms in e^{−2σR}
    for (r, s) in [(1.0, 20.0), (100.0, 1.0), (1.0, 290.0)] {
        let want = s / 3.0 * (r * r + (PI * PI - 6.0) / (12.0 * s * s));
        close(Tanh::new(r, s).wall_integral() / want, 1.0, 1e-12, "tanh");
    }
}

/// 100 m flat inside, a wall one metre thick, v = 1: minus 1.85e30 kg, nearly a solar mass.
#[test]
fn a_named_bubble_in_kilograms() {
    let metres = UnitSystem::geometrised(1.0, Charge::Gaussian);
    let e = total_energy(&Bubble::alcubierre(1.0, Wall::new(100.0, 101.0)));
    // by hand: (19600/12)(100²·1.01/12012 + 1/45045) m
    close(
        e,
        -19600.0 / 12.0 * (10100.0 / 12012.0 + 1.0 / 45045.0),
        1e-6,
        "metres",
    );
    let kg = metres.to_si(e, Dim::MASS);
    close(kg / -1.8494e30, 1.0, 1e-4, "kilograms");
    // four times as much at twice the speed
    let e2 = total_energy(&Bubble::alcubierre(2.0, Wall::new(100.0, 101.0)));
    close(e2 / e, 4.0, 1e-14, "v²");
}

fn opts() -> Options {
    Options {
        h_max: 0.01,
        ..Options::default()
    }
}

/// The centre falls freely, its clock reads t, and it feels no tide, at any speed; for the tanh profile the
/// curvature there is not zero, only its tidal part.
#[test]
fn the_centre_is_in_free_fall() {
    for v in [0.5, 2.0] {
        for b in [Bubble::alcubierre(v, TANH), Bubble::natario(v, TANH)] {
            let c = [0.0; 4];
            let g = christoffel::<_, f64>(&Comoving(b), &c);
            for i in 0..4 {
                assert_eq!(g[i][0][0], 0.0);
            }
            let rm = riemann::<_, f64>(&Comoving(b), &c);
            for i in 0..4 {
                for j in 0..4 {
                    close(rm[i][0][j][0], 0.0, 1e-13, "tide");
                }
            }
            assert!(kretschmann::<_, f64>(&Comoving(b), &c).abs() > 1e-6);
            // the same in the lab chart, integrated: u = (1, v, 0, 0), x = vt and proper time t
            let u = [1.0, v, 0.0, 0.0];
            let p = lower(&Lab(b), &c, &u);
            let y = [0.0, 0.0, 0.0, 0.0, p[0], p[1], p[2], p[3]];
            let tr = trace(&Lab(b), y, 5.0, opts(), |_| None, None);
            assert_eq!(tr.stop, Stop::End);
            close(tr.y[0], 5.0, 1e-11, "t = proper time");
            close(tr.y[1], 5.0 * v, 1e-10, "x = vt");
        }
    }
}

/// Dust at rest far ahead rides the flow: p = −dt all along, and its total displacement is the quadrature's.
#[test]
fn dust_is_dragged_along_and_left_behind() {
    let rho = 1.1;
    let mut seen = vec![];
    for v in [0.5, 2.0] {
        let b = Bubble::alcubierre(v, wall());
        let y = [0.0, 2.0, 0.6 * rho, 0.8 * rho, -1.0, 0.0, 0.0, 0.0];
        let t = 60.0;
        let tr = trace(&Lab(b), y, t, opts(), |_| None, None);
        assert!(v * t > 25.0); // long gone past
        close(tr.y[4], -1.0, 1e-9, "p_t");
        for k in 5..8 {
            close(tr.y[k], 0.0, 1e-9, "p_i");
        }
        seen.push(tr.y[1] - 2.0);
        close(tr.y[1] - 2.0, dust_drag(&b, rho), 1e-7, "drag");
        close(tr.y[2], 0.6 * rho, 1e-12, "y");
    }
    close(seen[0], seen[1], 1e-7, "the speed does not matter");
    // close passes, where 1 − f is lost in rounding if it is formed from f: mpmath, 40 digits
    let slow = Bubble::alcubierre(0.5, wall());
    for (rho, want) in [
        (1.25, 0.6526470345152233),
        (1.1, 14.427645036948696),
        (1.00001, 784069759071621.8),
        (1.000000001, 7.840192792126048e28),
    ] {
        // the function's own sensitivity to rho is 7/2 of the relative distance to the wall
        let tol = 1e-12 + 4.0 * 2.3e-16 / (rho - 1.0);
        close(dust_drag(&slow, rho) / want, 1.0, tol, "close pass");
    }
    let soft = Bubble::alcubierre(0.5, Tanh::new(1.0, 8.0));
    for (rho, want) in [
        (0.9, 3.019686197687574),
        (0.1, 575032.8527832058),
        (1e-6, 109048451701.56188),
    ] {
        close(dust_drag(&soft, rho) / want, 1.0, 1e-11, "close pass, tanh");
    }
    // on a line that meets the flat inside, a grain never gets through the wall
    let b = Bubble::alcubierre(2.0, wall());
    assert!(dust_drag(&b, 0.9).is_infinite());
    let y = [0.0, 2.0, 0.9, 0.0, -1.0, 0.0, 0.0, 0.0];
    let tr = trace(&Comoving(b), y, 200.0, opts(), |_| None, None);
    let r = (tr.y[1] * tr.y[1] + 0.81).sqrt();
    assert!(tr.y[1] > 0.0 && r > 1.0 && r < 1.05, "r = {r}");
}

/// Duals of duals through the profile: ∂f/∂u of the tanh profile is regular at the centre.
#[test]
fn regular_at_the_centre() {
    let f = TANH.f(Dual::var(0.0));
    // f = 1 − σ²u/cosh²σR + …
    close(f.v, 1.0, 0.0, "f(0)");
    close(f.d, -16.0 / 4.0f64.cosh().powi(2), 1e-15, "df/du(0)");
}
