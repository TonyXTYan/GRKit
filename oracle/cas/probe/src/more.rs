//! The calls that `lean/bridge` needs beyond those of `oracle/cas`: functions that a theorem covers and nothing else compared.

use grkit_arrival::Interval;
use grkit_bridges::{kruskal::Region, wormhole, BlackBounce, CompactThroat, Cycloid, Kruskal};
use grkit_metric::metric::{self, Metric};
use grkit_metric::ode::{self, Options};
use grkit_metric::real::{seed, Dual, Jet4};
use grkit_metric::{
    circular, geodesic, Constants, KerrNewman, KerrSchild, ReissnerNordstrom, StaticSpherical,
};
use grkit_prec::{mag::Mag, Ball};
use grkit_render::shift::{self, Camera, Frame, KerrPoint, Stationary};
use grkit_warp::{light, matter, Bubble, Comoving, Shape, Tanh, Wall};
use std::cell::RefCell;

fn f(v: &[f64]) -> Vec<String> {
    v.iter().map(|x| format!("{x:?}")).collect()
}

fn one_step(h: f64) -> Options {
    Options {
        rtol: 1e-7,
        atol: 1e-9,
        h0: h,
        ..Options::default()
    }
}

/// x[4], two covectors: det, inverse, ∂g, g(p, p), raised, lowered, p_t completed, the geodesic equation twice, then the wide trace
fn tensor<M: Metric>(m: &M, a: &[f64]) -> Vec<f64> {
    let (x, p, q) = (
        [a[0], a[1], a[2], a[3]],
        [a[4], a[5], a[6], a[7]],
        [a[8], a[9], a[10], a[11]],
    );
    let g = m.components(&x);
    let mut v = vec![metric::det(&g), metric::norm_covector(m, &x, &p)];
    v.extend(metric::inverse(&g).concat());
    v.extend(metric::metric_derivatives(m, &x).concat().concat());
    v.extend(metric::raise(m, &x, &p));
    v.extend(metric::lower(m, &x, &q));
    v.extend(metric::complete_momentum(m, &x, &p, 0, 1.0, -1.0));
    let y = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    v.extend(metric::geodesic_rhs(m, &y));
    v.extend(metric::geodesic_rhs_jet(m, &y));
    v
}

fn ring<M: Metric>(m: &M, r: f64, prograde: bool) -> Vec<f64> {
    let (e, l) = circular::energy_momentum(m, r, prograde);
    vec![
        circular::omega(m, r, prograde),
        circular::norm_n(m, r, prograde),
        e,
        l,
        circular::de_dr(m, r, prograde),
        circular::photon_impact(m, r, prograde),
    ]
}

fn throat<S: StaticSpherical>(s: &S, r: f64) -> Vec<f64> {
    let h = wormhole::shape(s, r);
    vec![h.r, h.r_l, h.r_ll, h.phi_l, h.phi_ll, h.shape_function()]
}

/// place, a unit direction, u, w; a light ray traced back from the centre along the direction for `t`
fn bubble<S: Shape>(b: Bubble<S>, a: &[f64]) -> Vec<f64> {
    let (d, n) = ([a[0], a[1], a[2]], [a[3], a[4], a[5]]);
    let c = Comoving(b);
    let x = [0.0, d[0], d[1], d[2]];
    let mut v = c.wind(&d).to_vec();
    v.extend(light::null_momentum(&b, &d, &n, a[6]));
    let w = c.wind(&d);
    let k = |s: f64| [1.0, w[0] + s * n[0], w[1] + s * n[1], w[2] + s * n[2]];
    v.push(matter::stress(&c, &x, &k(0.0), &k(0.0)));
    v.push(matter::stress(&c, &x, &k(1.0), &k(1.0)));
    let g = matter::einstein(&c, &x);
    v.push(
        (0..16)
            .map(|i| g[i / 4][i % 4] * k(0.0)[i / 4] * k(1.0)[i % 4])
            .sum::<f64>(),
    );
    v.push(matter::stress(&c, &x, &k(0.0), &k(1.0)));
    let s = light::sight(&b, &n, a[7]);
    v.extend(s.from);
    v.push(s.shift);
    v
}

fn warp(a: &[f64]) -> Vec<f64> {
    match (a[0] != 0.0, a[1] != 0.0) {
        (false, false) => bubble(Bubble::alcubierre(a[4], Wall::new(a[2], a[3])), &a[5..]),
        (true, false) => bubble(Bubble::natario(a[4], Wall::new(a[2], a[3])), &a[5..]),
        (false, true) => bubble(Bubble::alcubierre(a[4], Tanh::new(a[2], a[3])), &a[5..]),
        (true, true) => bubble(Bubble::natario(a[4], Tanh::new(a[2], a[3])), &a[5..]),
    }
}

pub fn call(name: &str, a: &[f64], w: &[&str]) -> Option<Vec<String>> {
    Some(match name {
        "tensor" => match w[0] {
            "kn" => f(&tensor(&KerrNewman::new(a[0], a[1], a[2]), &a[3..])),
            "ks" => f(&tensor(&KerrSchild::new(a[0], a[1], a[2]), &a[3..])),
            _ => return None,
        },
        "circle" => f(&ring(&KerrNewman::new(a[0], a[1], a[2]), a[3], a[4] != 0.0)),
        "duals" => {
            let (d, k) = (Dual::var(a[0]), Dual::constant(a[1]));
            let s = seed(&[a[0], a[1], 0.0, 0.0], Some(1));
            let j = Jet4::var(a[0], 2);
            f(&[
                d.v, d.d, k.v, k.d, s[0].v, s[0].d, s[1].v, s[1].d, j.v, j.d[0], j.d[2],
            ])
        }
        "horizons_in" => {
            let (p, m) = KerrNewman::new(a[0], a[1], a[2]).horizons_in::<f64>();
            f(&[p, m])
        }
        "shadow_point" => {
            let (x, y) = KerrNewman::new(a[0], a[1], a[2]).shadow_point(a[3], a[4]);
            f(&[x, y])
        }
        // a r θ λ ω | what a static observer and one that turns with ω measure
        "static_kerr" => {
            let p = KerrPoint::new(a[0], a[1], a[2]);
            match (Stationary::static_at(&p), Stationary::at(&p, a[4])) {
                (Some(s), Some(o)) => f(&[s.ut, s.omega, shift::g_stationary(&o, &s, a[3])]),
                _ => vec!["none".into()],
            }
        }
        // a r θ, β: relative to the static frame
        "beta_zamo" => {
            let p = KerrPoint::new(a[0], a[1], a[2]);
            match Camera::new(p, Frame::Static, [a[3], a[4], a[5]]) {
                Some(c) => f(&c.beta_zamo()),
                None => vec!["none".into()],
            }
        }
        "small" => f(&[
            grkit_match::Patch::new(a[0]).capture_impact_parameter(a[1]),
            grkit_schwarzschild::Schwarzschild::new(a[0]).photon_sphere_radius(),
        ]),
        "patch_turning" => f(&[grkit_match::Patch::new(a[0]).time_from_turning(a[1], a[2])]),
        "bisect" => f(&[
            grkit_num::bisect(|x| x * x * x - a[0], a[1], a[2], true),
            circular::bisect(a[1], a[2], |x| x * x * x < a[0]),
        ]),
        // to the bit
        "floats" => {
            let i = Interval::new(a[1].min(a[2]), a[1].max(a[2]));
            let mut v = f(&[grkit_prec::next_up(a[0]), grkit_prec::next_down(a[0])]);
            v.push(format!("{}", i.contains(a[0])));
            v.push(format!("{}", i.is_positive()));
            v
        }
        "zeros" => {
            let (n, z) = (Ball::<4>::nan(), Ball::<4>::zero());
            let m = Mag::from_f64_up(a[0]);
            let k = m.mul_2exp(a[1] as i64);
            vec![
                format!("{}", n.nan),
                format!("{}", z.nan),
                format!("{:?}", z.mid_f64()),
                format!("{}", z.r.m),
                format!("{}", m.m),
                format!("{}", m.e),
                format!("{}", k.m),
                format!("{}", k.e),
            ]
        }
        // m U V e μ² | region, bridge's radius at T = U, (U̇, V̇) outward and inward, F, energy of its covector
        "kruskal" => {
            let k = Kruskal::new(a[0]);
            let x = [a[1], a[2], 1.0, 0.0];
            let region = match k.region(&x) {
                Some(Region::Exterior) => 1.0,
                Some(Region::BlackHole) => 2.0,
                Some(Region::OtherExterior) => 3.0,
                Some(Region::WhiteHole) => 4.0,
                None => 0.0,
            };
            let (o, i) = (
                k.radial_velocity(&x, a[3], a[4], true),
                k.radial_velocity(&x, a[3], a[4], false),
            );
            let p = metric::lower(&k, &x, &[o[0], o[1], 0.0, 0.0]);
            f(&[
                region,
                k.bridge_radius(a[1]),
                o[0],
                o[1],
                i[0],
                i[1],
                k.conformal_factor(&x),
                k.energy(&x, &p),
            ])
        }
        "cycloid_angle" => f(&[Cycloid::new(a[0], a[1]).angle(a[2])]),
        "throat" => match w[0] {
            "rn" => f(&throat(&ReissnerNordstrom::new(a[0], a[1]), a[2])),
            "bounce" => f(&throat(&BlackBounce::new(a[0], a[1]), a[2])),
            _ => f(&throat(&CompactThroat::new(a[0], a[1]), a[2])),
        },
        "bubble" => f(&warp(a)),
        // DOP853. y′ = (y₂, −sin y₁ + ½ y₁ y₂) from (a₀, a₁): the first two steps from h = a₂, whose second length shows the estimate
        "high_order" => {
            let seen = RefCell::new(vec![]);
            ode::integrate_high_order(
                |y| [y[1], -y[0].sin() + 0.5 * y[0] * y[1]],
                [a[0], a[1]],
                1e3,
                one_step(a[2]),
                |_| {
                    if seen.borrow().len() == 3 {
                        Some(1)
                    } else {
                        None
                    }
                },
                |l, y: &[f64; 2]| seen.borrow_mut().push([l, y[0], y[1]]),
            );
            f(&seen.into_inner().concat())
        }
        // m a q | y[8] | λ: the same geodesic by both integrators, then a Mino-time orbit by both
        "two_ways" => {
            let m = KerrNewman::new(a[0], a[1], a[2]);
            let y: [f64; 8] = core::array::from_fn(|i| a[3 + i]);
            let o = Options::default();
            let mut v = geodesic::trace(&m, y, a[11], o, |_| None, None).y.to_vec();
            v.extend(geodesic::trace_high_order(&m, y, a[11], o, |_| None, None).y);
            let c = Constants {
                e: a[12],
                l: a[13],
                carter: a[14],
                mu2: 1.0,
            };
            let z = [0.0, a[15], a[16], 0.0, 0.0, 0.0];
            v.extend(m.integrate_mino(z, &c, a[17], o, |_| None, |_, _| {}).y);
            v.extend(
                m.integrate_mino_high_order(z, &c, a[17], o, |_| None, |_, _| {})
                    .y,
            );
            f(&v)
        }
        _ => return None,
    })
}
