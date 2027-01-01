//! `bridge.*`: the public functions of `grkit-bridges`.

use grkit_bridges::diagrams;
use grkit_bridges::kruskal::Region;
use grkit_bridges::{kruskal, radial, wormhole, BlackBounce, CompactThroat, Cycloid, Kruskal};
use grkit_metric::{EllisWormhole, StaticSpherical};

fn throat<S: StaticSpherical>(name: &str, s: &S, a: &[f64]) -> Vec<f64> {
    match name {
        // r v | ρ p_l p_t, 8π(ρ + p_l), radial and lateral tide
        "shape" => {
            let h = wormhole::shape(s, a[0]);
            let (m, t) = (h.matter(), h.tide(a[1]));
            vec![m.rho, m.p_radial, m.p_tangential, h.null_energy(), t.radial, t.lateral]
        }
        // the path
        "null" => vec![wormhole::null_energy(s, a)],
        // v e b, the path
        "cross" => {
            let (p, q) = (
                wormhole::cross_at_speed(s, &a[3..], a[0]),
                wormhole::cross_freely(s, &a[3..], a[1]),
            );
            vec![p.0, p.1, q.0, q.1, wormhole::light_angle(s, &a[3..], a[2])]
        }
        _ => panic!("bridge.{name}"),
    }
}

/// `kind` is the first word after the name, `a` the words that are numbers.
pub fn call(name: &str, kind: &str, a: &[f64]) -> Vec<f64> {
    match (name, kind) {
        ("ratio", _) => vec![kruskal::areal_ratio(a[0])],
        // m r_max η | τ r U V
        ("cycloid", _) => {
            let c = Cycloid::new(a[0], a[1]);
            let e = c.at(a[2]);
            vec![e.tau, e.r, e.u, e.v, c.energy(), c.time_outside()]
        }
        // m t r | U V
        ("static", _) => Kruskal::new(a[0]).from_static(a[1], a[2]).to_vec(),
        // m q e r | turning radius, τ, period, κ at r, and the two shifts for ṙ < 0
        ("radial", _) => {
            let h = grkit_metric::ReissnerNordstrom::new(a[0], a[1]);
            let aa = h.a(a[3]);
            let (i, o) = radial::light_shift(aa, a[2], -(a[2] * a[2] - aa).sqrt());
            vec![
                radial::turning_radius(a[0], a[1], a[2]),
                radial::proper_time(a[0], a[1], a[2], a[3]),
                radial::bounce_period(a[0], a[2]),
                radial::surface_gravity(&h, a[3]),
                i,
                o,
            ]
        }
        ("compact_energy", _) => vec![CompactThroat::new(a[0], a[1]).energy()],
        ("ellis_through", _) => vec![wormhole::ellis_through_angle(a[0], a[1])],
        // diagram maps: crates/grkit-bridges/src/diagrams.rs
        ("minkowski", _) => diagrams::minkowski_penrose(a[0], a[1]).to_vec(),
        ("tortoise_s", _) => vec![diagrams::tortoise_schwarzschild(a[0], a[1])],
        ("uv", _) => {
            let region = match a[3] as i32 {
                1 => Region::Exterior,
                2 => Region::BlackHole,
                3 => Region::OtherExterior,
                _ => Region::WhiteHole,
            };
            diagrams::schwarzschild_to_uv(a[0], a[1], a[2], region).to_vec()
        }
        ("penrose_s", _) => {
            let region = match a[3] as i32 {
                1 => Region::Exterior,
                2 => Region::BlackHole,
                3 => Region::OtherExterior,
                _ => Region::WhiteHole,
            };
            diagrams::schwarzschild_penrose(a[0], a[1], a[2], region).to_vec()
        }
        ("inverse", _) => {
            let (t, r, region) = diagrams::kruskal_to_schwarzschild(a[0], a[1], a[2]);
            let code = match region {
                Some(Region::Exterior) => 1.0,
                Some(Region::BlackHole) => 2.0,
                Some(Region::OtherExterior) => 3.0,
                Some(Region::WhiteHole) => 4.0,
                None => 0.0,
            };
            vec![t, r, code]
        }
        ("tortoise_rn", _) => vec![diagrams::tortoise_rn(a[0], a[1], a[2])],
        ("tortoise_k", _) => vec![diagrams::tortoise_kottler(a[0], a[1], a[2])],
        ("kottler_h", _) => {
            let (b, c) = diagrams::kottler_horizons(a[0], a[1]);
            vec![b, c]
        }
        ("collapse", _) => diagrams::collapse_surface(a[0], a[1], a[2]).to_vec(),
        (_, "compact") => throat(name, &CompactThroat::new(a[0], a[1]), &a[2..]),
        (_, "bounce") => throat(name, &BlackBounce::new(a[0], a[1]), &a[2..]),
        (_, "ellis") => throat(name, &EllisWormhole::new(a[0]), &a[2..]),
        _ => panic!("bridge.{name} {kind}"),
    }
}
