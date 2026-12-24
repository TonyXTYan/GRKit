//! A measured hole from SI to the sky: `cargo run --release -p grkit-metric --example measured`.
//!
//! The mass and distance are those of Sagittarius A* (GRAVITY Collaboration 2022, A&A 657, L12: 4.297 ± 0.012 million
//! Suns at 8277 ± 9 pc, statistical errors). Their correlation (0.9) and the spin (0.5 ± 0.1) are made up for the example.

use grkit_metric::conventions::{Conventions, Object};
use grkit_metric::measured::MeasuredHole;
use grkit_metric::{metric::ricci, KerrNewman, Kottler};
use srkit_core::systems::{Charge, Dim, UnitSystem};
use srkit_core::units::{GM_SUN_MEASURED, PARSEC};
use srkit_uncertain::Uncertain;

type U = Uncertain<3>;

fn main() {
    let si = UnitSystem::SI;
    let metres = UnitSystem::geometrised(1.0, Charge::Gaussian);

    // mass and distance from one fit, the spin on its own
    let (sm, sd, rho) = (0.012e6, 9.0, 0.9);
    let cov = [
        [sm * sm, rho * sm * sd, 0.0],
        [rho * sm * sd, sd * sd, 0.0],
        [0.0, 0.0, 0.01],
    ];
    let [suns, parsecs, chi] = U::correlated([4.297e6, 8277.0, 0.5], cov).unwrap();
    // through GM, not kilograms, so G's error never enters; the Sun's GM is good to 8 in 10¹³
    let gm = suns * GM_SUN_MEASURED.value;
    let m = gm * si.convert(1.0, Dim::GRAVITATIONAL_PARAMETER, &metres);
    let hole = MeasuredHole::from_spin(m, chi);

    println!("M = GM/c²               {m} m");
    println!("χ                       {chi}");
    let t = hole.through(|h| [h.horizons().0, h.isco_kerr(true), h.photon_orbit_kerr(true)]);
    for (name, r) in ["horizon", "ISCO", "photon orbit"].iter().zip(t.out) {
        println!(
            "{name:<13} in metres {r}\n              in M      {}",
            r / m
        );
    }

    // the shadow of a hole that does not turn, 2√27 M/D, in microarcseconds
    let shadow = |h: KerrNewman, [d]: [f64; 1]| {
        [2.0 * 27f64.sqrt() * h.m / d * (180.0 / core::f64::consts::PI) * 3.6e9]
    };
    let d = parsecs * PARSEC;
    println!(
        "shadow, M and D from one fit   {} µas",
        hole.through_with(&[d], shadow).out[0]
    );
    let alone = U::independent([m.v, d.v, 0.0], [m.sigma(), d.sigma(), 0.0]);
    let apart = MeasuredHole::from_spin(alone[0], 0.0.into());
    println!(
        "shadow, correlation forgotten  {} µas",
        apart.through_with(&[alone[1]], shadow).out[0]
    );

    println!("\nχ = 0.99 ± 0.004: too close to 1 for a σ");
    let fast = MeasuredHole::from_spin(U::exact(1.0), U::source(0.99, 0.004, 0));
    let isco = |h: KerrNewman| {
        // the closed form goes on past χ = 1, where there is no horizon
        if h.horizons().0.is_nan() {
            f64::NAN
        } else {
            h.isco_kerr(true)
        }
    };
    let t = fast.through(|h| [h.isco_kerr(true)]);
    println!("ISCO in M: {}, usable: {}", t.out[0], t.is_linear(0));
    let mut buf = [0.0; 20_000];
    let s = fast.monte_carlo(&[], |h, []| isco(h), 1, &mut buf);
    println!(
        "sampled:   median {:.3}, 68% between {:.3} and {:.3}; {:.1}% of the draws are no black hole",
        s.median,
        s.low,
        s.high,
        100.0 * s.outside as f64 / s.draws as f64
    );

    println!("\nΛ = 0.001 in three conventions: R_rr against Λ g_rr");
    let h = Kottler::new(1.0, 1e-3);
    let x = [0.0, 7.0, 1.1, 0.4];
    let (r, g): ([[f64; 4]; 4], _) = (ricci(&h, &x), grkit_metric::Metric::components(&h, &x));
    for (name, c) in [
        ("MTW, GRKit       ", Conventions::MTW),
        ("Weinberg         ", Conventions::WEINBERG),
        ("Landau & Lifshitz", Conventions::LANDAU_LIFSHITZ),
    ] {
        println!(
            "{name} {:?}: {:+.6}, {:+.6}",
            c.signs(),
            r[1][1] * c.sign(Object::Ricci),
            1e-3 * g[1][1] * c.sign(Object::Metric)
        );
    }
}
