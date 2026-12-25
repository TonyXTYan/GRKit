//! `grkit-warp`: every call starts with flow (0 Alcubierre, 1 Natário), profile (0 wall, 1 tanh), its two numbers, v.

use grkit_warp::{light, matter, Bubble, Comoving, Shape, Tanh, Wall};

pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    if a[1] == 0.0 {
        with(name, a, Wall::new(a[2], a[3]))
    } else {
        with(name, a, Tanh::new(a[2], a[3]))
    }
}

fn with<S: Shape>(name: &str, a: &[f64], s: S) -> Vec<f64> {
    let b = if a[0] == 0.0 {
        Bubble::alcubierre(a[4], s)
    } else {
        Bubble::natario(a[4], s)
    };
    let a = &a[5..];
    let at = |i: usize| [a[i], a[i + 1], a[i + 2]];
    match name {
        "shape" => {
            let (f, f1, f2) = s.radial(a[0]);
            vec![f, f1, f2]
        }
        "einstein" => matter::einstein(&Comoving(b), &[0.0, a[0], a[1], a[2]]).concat(),
        "matter" => vec![
            matter::expansion(&b, &at(0)),
            matter::energy_density(&b, &at(0)),
            matter::null_energy_axial(&b, &at(0), true),
            matter::null_energy_axial(&b, &at(0), false),
        ],
        "strain" => matter::strain(&b, &at(0)).concat(),
        "total" => vec![
            matter::total_energy(&b),
            s.wall_integral(),
            s.bend_integral(),
            light::horizon_radius(&b),
            light::horizon_rate(&b),
        ],
        // from, to, distance from the axis
        "axis" => vec![
            light::axis_time(&b, a[0], a[1]),
            light::axis_lead(&b),
            light::dust_drag(&b, a[2]),
        ],
        // place, direction, time
        "ray" => {
            let r = light::follow(&b, &at(0), &at(3), a[6]);
            vec![
                r.t, r.at[0], r.at[1], r.at[2], r.dir[0], r.dir[1], r.dir[2], r.omega, r.lambda,
            ]
        }
        "cone" => {
            let m = light::mach_cone(&b);
            vec![m.half_angle, m.apex]
        }
        _ => vec![f64::NAN],
    }
}
