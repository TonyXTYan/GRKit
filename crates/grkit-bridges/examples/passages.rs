//! The reference geodesics and numbers of `docs/bridges.md`:
//! `cargo run --release -p grkit-bridges --example passages`.

use grkit_bridges::radial::{
    bounce_period, light_shift, proper_time, surface_gravity, turning_radius,
};
use grkit_bridges::wormhole::{
    cross_at_speed, cross_freely, ellis_through_angle, null_energy, shape,
};
use grkit_bridges::{BlackBounce, CompactThroat, Cycloid, Kruskal, MODELS};
use grkit_metric::geodesic::trace;
use grkit_metric::metric::lower;
use grkit_metric::ode::Options;
use grkit_metric::{EllisWormhole, ReissnerNordstrom, StaticSpherical};

const PI: f64 = std::f64::consts::PI;
const C: f64 = 299_792_458.0;
/// c²/G in kg/m, CODATA 2018 (G to 2.2e-5).
const KG_PER_M: f64 = C * C / 6.674_30e-11;

fn main() {
    println!("## Models\n");
    println!("| id | standing | passes | stopped by | matter |\n|---|---|---|---|---|");
    for m in MODELS {
        println!(
            "| `{}` | {} | {} | {} | {} |",
            m.id,
            m.standing.as_str(),
            m.passes,
            m.stopped_by,
            m.matter
        );
    }

    println!("\n## A: out of the white hole, M = 1, top at 10 M\n");
    println!("| r | region | tau | U | V | r integrated - r |\n|---|---|---|---|---|---|");
    let k = Kruskal::new(1.0);
    let c = Cycloid::new(1.0, 10.0);
    let first = c.at(-c.angle(0.5));
    let x0 = [first.u, first.v, 0.5 * PI, 0.0];
    let u0 = k.radial_velocity(&x0, c.energy(), 1.0, true);
    let p = lower(&k, &x0, &[u0[0], u0[1], 0.0, 0.0]);
    let y0 = [x0[0], x0[1], x0[2], x0[3], p[0], p[1], p[2], p[3]];
    let opts = Options {
        atol: 1e-20,
        ..Options::default()
    };
    for (r, sign) in [
        (0.5, -1.0),
        (2.0, -1.0),
        (6.0, -1.0),
        (10.0, 1.0),
        (6.0, 1.0),
        (2.0, 1.0),
        (0.5, 1.0),
    ] {
        let e = c.at(sign * c.angle(r));
        let y = trace(&k, y0, e.tau - first.tau, opts, |_| None, None).y;
        let region = match k.region(&[e.u, e.v, 0.0, 0.0]) {
            _ if r == 2.0 => "horizon".into(),
            Some(r) => format!("{r:?}"),
            None => "-".into(),
        };
        println!(
            "| {r} | {region} | {:.6} | {:.6e} | {:.6e} | {:.0e} |",
            e.tau,
            e.u,
            e.v,
            k.radius(&[y[0], y[1], 0.0, 0.0]) - r
        );
    }
    println!("\nproper time outside r = 2M: {:.6} M", c.time_outside());
    println!(
        "E = 1, singularity to 2M: {:.6} M",
        proper_time(1.0, 0.0, 1.0, 2.0)
    );
    println!("the bridge's narrowest radius, in M, at T:");
    for t in [0.0, 0.5, 0.9, 0.99, 1.0] {
        println!("  T = {t}: {:.4}", k.bridge_radius(t));
    }

    println!("\n## B: through a charged hole, M = 1, E = 1, start at 10 M\n");
    println!("| Q | r+ | r- | turn | tau, r+ in to r+ out | tau, r- in to r- out | kappa- |");
    println!("|---|---|---|---|---|---|---|");
    for q in [0.1, 0.5, 0.8, 0.99] {
        let h = ReissnerNordstrom::new(1.0, q);
        let (rp, rm) = h.horizons();
        println!(
            "| {q} | {rp:.6} | {rm:.6} | {:.6} | {:.6} | {:.6} | {:.4} |",
            turning_radius(1.0, q, 1.0),
            2.0 * proper_time(1.0, q, 1.0, rp),
            2.0 * proper_time(1.0, q, 1.0, rm),
            surface_gravity(&h, rm)
        );
    }
    println!(
        "\nE = 0.9, one universe to the next: {:.4} M",
        bounce_period(1.0, 0.9)
    );
    println!("\nlight met just outside r- (Q = 0.8, E = -1, ingoing light of unit energy)\n");
    println!("| proper time left, M | shift | shift * kappa * time left |\n|---|---|---|");
    let h = ReissnerNordstrom::new(1.0, 0.8);
    let rm = h.horizons().1;
    let kappa = -surface_gravity(&h, rm);
    for i in [1, 2, 4, 6, 8] {
        let r = rm + 10f64.powi(-i);
        let left = proper_time(1.0, 0.8, 1.0, r) - proper_time(1.0, 0.8, 1.0, rm);
        let w = light_shift(h.a(r), -1.0, -(1.0 - h.a(r)).sqrt()).0;
        println!("| {left:.3e} | {w:.4e} | {:.6} |", w * kappa * left);
    }

    println!("\n## C: throats that can be crossed\n");
    println!("| throat | 8 pi rho b0^2 | 8 pi (rho+p) b0^2 | null-energy integral * b0 | lateral tide / v^2, 1/b0^2 |");
    println!("|---|---|---|---|---|");
    fn row<S: StaticSpherical>(name: &str, s: &S, b0: f64, l: f64) {
        let h = shape(s, 0.0);
        println!(
            "| {name} | {:.4} | {:.4} | {:.4} | {:.4} |",
            8.0 * PI * h.matter().rho * b0 * b0,
            h.null_energy() * b0 * b0,
            null_energy(s, &[-l, 0.0, l]) * b0,
            h.r_ll / h.r * b0 * b0
        );
    }
    row("Ellis", &EllisWormhole::new(1.0), 1.0, 1e4);
    for a in [2.0, 1.0, 0.1] {
        let name = format!("compact, a = {a} b0");
        row(&name, &CompactThroat::new(1.0, a), 1.0, a);
    }
    row(
        "black bounce, a = 2.2 M",
        &BlackBounce::new(1.0, 2.2),
        2.2,
        2.2e4,
    );
    row(
        "black bounce, a = 4 M",
        &BlackBounce::new(1.0, 4.0),
        4.0,
        4e4,
    );
    for a in [2.0, 1.0, 0.1] {
        println!(
            "compact, a = {a} b0: volume energy {:.4} b0",
            CompactThroat::new(1.0, a).energy()
        );
    }

    println!("\n### A walk through a compact throat, b0 = a = 10 m, stations at 100 m");
    let w = CompactThroat::new(10.0, 10.0);
    // tide = v² R_ll/R per metre; 1 g over a 2 m traveller
    let v = (9.80665 / 2.0 / (shape(&w, 0.0).r_ll / shape(&w, 0.0).r)).sqrt();
    let (t, tau) = cross_at_speed(&w, &[-100.0, 0.0, 100.0], v / C);
    println!(
        "  fastest for 1 g across 2 m: {v:.3} m/s; {:.3} s; clocks differ by {:.1e} s",
        t / C,
        // t(1 − 1/γ) = ½tv²/c²: as a difference it would be all rounding
        0.5 * t / C * (v / C) * (v / C)
    );
    assert!((t - tau).abs() < 1e-9 * t);
    println!("  energy of the matter: {:.3e} kg", w.energy() * KG_PER_M);

    println!("\n### Free fall from rest far away through a black bounce, r = 12 M to -12 M");
    for a in [2.01, 2.2, 4.0] {
        let (t, tau) = cross_freely(&BlackBounce::new(1.0, a), &[12.0, 0.0, -12.0], 1.0);
        println!("  a = {a} M: tau {tau:.4} M, static time {t:.4} M");
    }
    println!("\n### Light through an Ellis throat, impact parameter b: angle swept");
    for b in [0.1, 0.5, 0.9, 0.999] {
        println!("  b = {b} b0: {:.6}", ellis_through_angle(1.0, b));
    }
}
