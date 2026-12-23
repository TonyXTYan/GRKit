//! The calls that only `lean/bridge/compare.py` makes: intervals, balls and bounds bit by bit, single steps, the certified ray.

use crate::{ball, f, mag, Out};
use grkit_arrival::interval::{down, up};
use grkit_arrival::{arrival, image, Interval};
use grkit_metric::ode::{integrate, Options};
use grkit_metric::{
    kerr_schild, Constants, KerrNewman, KerrSchild, Kottler, Metric, ReissnerNordstrom,
};
use grkit_prec::mag::Mag;
use grkit_prec::{Ball, Scalar};
use grkit_render::merger_map::normal_tetrad;
use grkit_render::shift::{keplerian, KerrPoint, Stationary};
use grkit_schwarzschild::{Fate, Schwarzschild};
use srkit_core::causal::Resolution;
use srkit_core::time::Timestamp;

fn ends(v: &[Interval]) -> Out {
    f(&v.iter()
        .flat_map(|i| [i.lo(), i.hi()])
        .collect::<Vec<f64>>())
}

/// `x = a₀/a₁`, `y = a₂/a₃` with radii `a₄`, `a₅` added, the whole number `a₆`: both balls, then every operation.
fn balls<const W: usize>(a: &[f64]) -> Out {
    let b = |i: usize| Ball::<W>::from_f64(a[i]);
    let grow = |x: Ball<W>, r: f64| x.inflate_mag(&Mag::from_f64_up(r));
    let (x, y) = (grow(b(0).div_b(&b(1)), a[4]), grow(b(2).div_b(&b(3)), a[5]));
    let n = a[6] as i64;
    let out = [
        x,
        y,
        x.add_b(&y),
        x.sub_b(&y),
        x.mul_b(&y),
        x.div_b(&y),
        x.sqrt_b(),
        x.div_u64(n.unsigned_abs()),
        x.hull_b(&y),
        Ball::from_i64(n),
    ];
    let mut v: Out = out.iter().map(ball).collect();
    v.push(ball(&x.widen::<4>()));
    v.extend(
        [
            x.mid_mag_up(),
            x.mid_mag_down(),
            x.lower_abs(),
            x.abs_up_mag(),
        ]
        .iter()
        .map(mag),
    );
    v.push(format!("{:?} {}", x.le_i64(n), x.is_pos()));
    v
}

/// Two bounds and a power: every operation of `Mag`.
fn mags(w: &[&str]) -> Out {
    let m = |k: usize| Mag {
        m: w[k].parse().expect("significand"),
        e: w[k + 1].parse().expect("exponent"),
    };
    let (x, y) = (m(0), m(2));
    let mut v: Out = [
        x.add_up(&y),
        x.sub_down(&y),
        x.mul_up(&y),
        x.mul_down(&y),
        x.div_up(&y).expect("not zero"),
        x.sqrt_down(),
        x.sqrt_up(),
        x.pow_up(w[4].parse().expect("power")),
    ]
    .iter()
    .map(mag)
    .collect();
    v.push(format!("{:?} {:?}", x.cmp_mag(&y), x.to_f64_up()));
    v
}

pub fn call(name: &str, a: &[f64], w: &[&str]) -> Out {
    match name {
        "steps" => f(&[up(a[0]), down(a[0])]),
        "ivl" => {
            let (x, y) = (Interval::new(a[0], a[1]), Interval::new(a[2], a[3]));
            ends(&[
                x,
                y,
                x + y,
                x - y,
                x * y,
                x / y,
                -x,
                x.sqrt(),
                x.hull(y),
                x.powi(a[4] as u32),
                Interval::pi(),
            ])
        }
        "certified" => match image(a[0], a[1], a[2], a[3], a[4] as u32, a[5]) {
            Err(_) => vec!["none".into()],
            Ok(r) => ends(&[r.b, r.sweep, r.time, r.periapsis.unwrap_or(Interval::ZERO)]),
        },
        "tick" => {
            // time of flight lo hi, ticks per second, emitted, now: two limbs
            let at = |k: usize| Timestamp::<2>::from_decimal(w[k]).expect("ticks");
            let res = Resolution::new(w[2].parse().expect("ticks a second"), 1).expect("allowed");
            vec![format!(
                "{:?}",
                arrival(Interval::new(a[0], a[1]), at(3), at(4), res)
            )]
        }
        "balls" => match w[0] {
            "4" => balls::<4>(&a[1..]),
            "8" => balls::<8>(&a[1..]),
            _ => balls::<16>(&a[1..]),
        },
        "mags" => mags(w),
        "dp" => {
            // one Dormand–Prince step of size a₀ for y' = (y₁ y₂, y₂ − y₀², sin y₀ + y₁), and the error it reports
            let o = Options {
                rtol: 1e3,
                atol: 1e3,
                h0: a[0],
                h_max: a[0].abs(),
                max_steps: 1,
            };
            let r = integrate(
                |y: &[f64; 3]| [y[1] * y[2], y[2] - y[0] * y[0], y[0].sin() + y[1]],
                [a[1], a[2], a[3]],
                a[0],
                o,
                |_| None,
                |_, _| {},
            );
            f(&r.y)
        }
        "kn" => {
            // M a Q | E L 𝒬 μ² | r θ p_r p_θ
            let k = KerrNewman::new(a[0], a[1], a[2]);
            let c = Constants {
                e: a[3],
                l: a[4],
                carter: a[5],
                mu2: a[6],
            };
            let (r, th) = (a[7], a[8]);
            let (hp, hm) = k.horizons();
            let mut v = vec![
                k.delta(r),
                hp,
                hm,
                k.ergosurface(th),
                k.photon_orbit_residual(r, true),
            ];
            v.extend([k.radial_potential(r, &c), k.polar_potential(th, &c)]);
            v.push(k.carter(&[0.0, r, th, 0.0], &[-a[3], a[9], a[10], a[4]]));
            v.extend(k.mino_rhs(&[0.0, r, th, 0.0, a[9], a[10]], &c));
            let (xi, eta) = k.spherical_photon_constants(r);
            v.extend([xi, eta]);
            f(&v)
        }
        "kerr" => {
            // M a r: the closed forms without charge, prograde and retrograde
            let k = KerrNewman::kerr(a[0], a[1]);
            f(&[true, false]
                .iter()
                .flat_map(|&p| {
                    [
                        k.photon_orbit_kerr(p),
                        k.isco_kerr(p),
                        k.circular_energy_kerr(a[2], p),
                    ]
                })
                .collect::<Vec<f64>>())
        }
        "chart" => {
            // M a Q | t r θ φ | v: one tangent vector's length in both charts
            let k = KerrNewman::new(a[0], a[1], a[2]);
            let x = [a[3], a[4], a[5], a[6]];
            let (y, j) = kerr_schild::bl_to_ks(&k, &x);
            let v = [a[7], a[8], a[9], a[10]];
            let u: [f64; 4] = core::array::from_fn(|i| (0..4).map(|n| j[i][n] * v[n]).sum());
            let len = |g: [[f64; 4]; 4], v: [f64; 4]| {
                (0..16)
                    .map(|n| g[n / 4][n % 4] * v[n / 4] * v[n % 4])
                    .sum::<f64>()
            };
            let s = KerrSchild::new(a[0], a[1], a[2]);
            let mut out = u.to_vec();
            out.extend([
                len(k.components(&x), v),
                len(s.components(&y), u),
                s.radius(&y),
            ]);
            f(&out)
        }
        "tetrad" => {
            // a Kerr–Schild hole's normal frame: its ten products under the metric
            let s = KerrSchild::new(a[0], a[1], a[2]);
            let x = [0.0, a[3], a[4], a[5]];
            let (g, e): ([[f64; 4]; 4], _) = (s.components(&x), normal_tetrad(&s, &x));
            let mut v = vec![];
            for i in 0..4 {
                for j in i..4 {
                    v.push(
                        (0..16)
                            .map(|n| g[n / 4][n % 4] * e[i][n / 4] * e[j][n % 4])
                            .sum(),
                    );
                }
            }
            f(&v)
        }
        "observers" => {
            // a r θ | Ω λ
            let p = KerrPoint::new(a[0], a[1], a[2]);
            let (z, k) = (
                Stationary::zamo(&p),
                keplerian(a[0], a[1]).expect("an orbit"),
            );
            let s = Stationary::at(&p, a[3]).map_or([f64::NAN; 3], |s| {
                [s.ut, s.v_zamo(&p), s.energy_per_e(a[4])]
            });
            f(&[
                p.minus_gtt(),
                z.ut,
                z.omega,
                k.ut,
                k.omega,
                s[0],
                s[1],
                s[2],
            ])
        }
        "static" => {
            // m r sin ψ
            let s = Schwarzschild::new(a[0]);
            let rho = s.isotropic_radius(a[1]);
            f(&[
                s.critical_impact_parameter(),
                s.static_rate(a[1]),
                s.impact_parameter(a[1], a[2]),
                rho,
                s.areal_radius(rho),
                s.isotropic_index(rho),
            ])
        }
        "leg" => {
            // m b r: from the periapsis outwards
            let s = Schwarzschild::new(a[0]);
            f(&[
                s.periapsis(a[1]),
                s.periapsis_above_photon_sphere(a[1]),
                s.sweep_from_periapsis(a[1], a[2]),
                s.sweep_from_periapsis_by_quadrature(a[1], a[2]),
                s.time_from_periapsis(a[1], a[2]),
                s.deflection(a[1]),
            ])
        }
        "launch" => match Schwarzschild::new(a[0]).launch(a[1], a[2], a[3], 0.0) {
            Fate::Escapes { sweep, .. } => f(&[1.0, sweep]),
            Fate::Absorbed { sweep, .. } => f(&[0.0, sweep]),
        },
        "charged" => {
            let s = ReissnerNordstrom::new(a[0], a[1]);
            let (p, m) = s.horizons();
            f(&[p, m, s.photon_sphere(), s.isco_residual(a[2])])
        }
        "kottler" => {
            let s = Kottler::new(a[0], a[1]);
            let (p, m) = s.horizons();
            f(&[
                p,
                m,
                s.photon_sphere(),
                s.static_radius(),
                s.isco_residual(a[2]),
            ])
        }
        _ => vec!["unknown".into()],
    }
}
