//! Reference numbers for the toy bubbles of docs/warp.md: `cargo run --release -p grkit-warp --example warp`.

use grkit_warp::light::{
    axis_lead, axis_time, dust_drag, follow, horizon_radius, horizon_rate, mach_cone, sight, Fate,
};
use grkit_warp::matter::{energy_density, expansion, null_energy_axial, total_energy};
use grkit_warp::{Bubble, Shape, Tanh, Wall};
use srkit_core::systems::{Charge, Dim, UnitSystem};

fn main() {
    let metres = UnitSystem::geometrised(1.0, Charge::Gaussian);
    let kg = |e: f64| metres.to_si(e, Dim::MASS);
    let wall = Wall::new(1.0, 1.5);

    println!("Matter for v = 1, flat inside r = 1, wall to r = 1.5 (lengths in units of the inner radius)");
    println!("       X       y    expansion  energy density  null, forward  null, backward");
    let b = Bubble::alcubierre(1.0, wall);
    for d in [
        [1.25, 0.0, 0.0],
        [0.0, 1.25, 0.0],
        [0.0, 1.1, 0.0],
        [-0.8, 0.96, 0.0],
        [2.0, 0.0, 0.0],
    ] {
        println!(
            "{:8.3}{:8.3}{:13.5}{:16.6}{:15.6}{:16.6}",
            d[0],
            d[1],
            expansion(&b, &d) + 0.0, // no minus on a zero
            energy_density(&b, &d) + 0.0,
            null_energy_axial(&b, &d, true) + 0.0,
            null_energy_axial(&b, &d, false) + 0.0
        );
    }

    println!("\nEnergy summed over a slice, v = 1, flat inside 100 m");
    println!("  wall/m     Alcubierre/kg       Natario/kg");
    for w in [100.0, 10.0, 1.0, 0.01] {
        let s = Wall::new(100.0, 100.0 + w);
        println!(
            "{w:8}{:18.4e}{:17.4e}",
            kg(total_energy(&Bubble::alcubierre(1.0, s))),
            kg(total_energy(&Bubble::natario(1.0, s)))
        );
    }
    let t = Tanh::new(100.0, 1.0);
    println!(
        "tanh profile, R = 100 m, sigma = 1/m: {:.4e} kg",
        kg(total_energy(&Bubble::alcubierre(1.0, t)))
    );

    println!("\nWhat the centre sees, same wall. Angles from the direction of flight, in degrees.");
    println!("   v    looking   light from  frequency   1 + v cos(from)");
    for v in [0.5, 2.0] {
        let b = Bubble::alcubierre(v, wall);
        for a in [0.0f64, 45.0, 90.0, 120.0, 135.0, 150.0, 170.0, 180.0] {
            let (s, c) = a.to_radians().sin_cos();
            let r = sight(&b, &[c, if a == 180.0 { 0.0 } else { s }, 0.0], 60.0);
            if r.ray.fate == Fate::Out {
                let from = r.from[1].atan2(r.from[0]).to_degrees();
                println!(
                    "{v:5.1}{a:10.0}{from:13.6}{:12.5e}{:18.5e}",
                    r.shift,
                    1.0 + v * r.from[0]
                );
            } else {
                println!("{v:5.1}{a:10.0}  dark: held at X = {:.6}", r.ray.at[0]);
            }
        }
    }

    println!("\nTimes along the axis, wall 1 to 1.5");
    println!("   v    centre to X=3   X=3 to centre   lead of a ray through over one beside");
    for v in [0.0, 0.5, 0.9, 2.0] {
        let b = Bubble::alcubierre(v, wall);
        println!(
            "{v:5.1}{:16.6}{:16.6}{:16.6}",
            axis_time(&b, 0.0, 3.0),
            axis_time(&b, 3.0, 0.0),
            axis_lead(&b)
        );
    }

    println!(
        "\nFast bubbles: where forward signals from the centre stop, and the cone they stay behind"
    );
    println!("   v        r_H      rate      cone angle/deg   apex Alcubierre   apex Natario");
    for v in [1.1, 1.5, 2.0, 5.0, 10.0] {
        let (b, n) = (Bubble::alcubierre(v, wall), Bubble::natario(v, wall));
        let m = mach_cone(&b);
        println!(
            "{v:5.1}{:11.6}{:10.5}{:16.4}{:18.6}{:15.6}",
            horizon_radius(&b),
            horizon_rate(&b),
            m.half_angle.to_degrees(),
            m.apex,
            mach_cone(&n).apex
        );
    }

    println!("\nA forward signal from the centre at v = 2, against t");
    let b = Bubble::alcubierre(2.0, wall);
    println!("       t      r_H - X     frequency for the observer there");
    for t in [1.0, 2.0, 3.0, 4.0] {
        let r = follow(&b, &[0.0; 3], &[1.0, 0.0, 0.0], t);
        println!(
            "{:8.4}{:13.3e}{:14.4e}",
            r.t,
            horizon_radius(&b) - r.at[0],
            r.omega
        );
    }

    println!("\nDust at rest in the lab, carried forward by the bubble as it passes");
    for rho in [1.02, 1.1, 1.25, 1.4] {
        println!("  {rho:5} from the axis: {:12.6}", dust_drag(&b, rho));
    }
    assert!(dust_drag(&b, wall.inner()).is_infinite());
}
