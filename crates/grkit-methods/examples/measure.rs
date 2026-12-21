//! Prints the measurements behind docs/methods.md: each approximate method's error against exact inside its
//! domain, and the superposed Kerr–Schild binary's vacuum residual and ray-bend difference against separation.
//! `cargo run --release -p grkit-methods --example measure`
use grkit_methods::binary::{vacuum_residual, Hole, SuperposedKerrSchild};
use grkit_methods::lens::*;
use grkit_methods::rays::scatter;
use grkit_metric::ode::Options;
use grkit_metric::{KerrNewman, KerrSchild};
use grkit_schwarzschild::Schwarzschild;

fn main() {
    let tol = 0.01;
    println!("## Born vs exact Kerr (tol {tol})\n");
    println!("| a/M | sense | b/M | measured err | predicted err | inside |");
    println!("|---|---|---|---|---|---|");
    for a in [0.0, 0.5, 0.9, 0.998] {
        let born = Born { m: 1.0, a, tol };
        let kerr = KerrNewman::kerr(1.0, a);
        for pro in [true, false] {
            let s = if pro { 1.0 } else { -1.0 };
            let bm = born.b_min(pro);
            for f in [0.5, 1.0, 2.0, 10.0] {
                let b = s * bm * f;
                let ex = kerr.deflection(b);
                let meas = born.deflection(b) / ex - 1.0;
                println!(
                    "| {a} | {} | {:.1} | {meas:.4e} | {:.4e} | {} |",
                    if pro { "pro" } else { "retro" },
                    b.abs(),
                    born.predicted_error(b),
                    Deflection::validity(&born, b).is_inside()
                );
            }
        }
    }
    println!("\n## SR patch vs exact Schwarzschild (tol {tol})\n");
    let sch = Schwarzschild::new(1.0);
    let patch = SrPatch { m: 1.0, tol };
    for f in [0.5, 1.0, 2.0, 10.0] {
        let b = patch.b_min() * f;
        let meas = patch.deflection(b) / Deflection::deflection(&sch, b) - 1.0;
        println!(
            "b {b:.1} meas {meas:.4e} pred {:.4e}",
            patch.predicted_error(b)
        );
    }
    println!("\n## Thin-lens ring vs exact (tol {tol})\n");
    let thin = ThinLensRing { m: 1.0, tol };
    let ex = SchwarzschildRing { m: 1.0 };
    println!("rho_min {:.1}", thin.rho_min());
    for rho in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7] {
        let e = ex.ring(rho);
        let meas = thin.ring(rho) / e - 1.0;
        let pred = thin.predicted_error(rho);
        println!(
            "rho {rho:e} meas {meas:.5e} pred {pred:.5e} ratio {:.5} (meas-pred)*rho {:.4}",
            meas / pred,
            (meas - pred) * rho
        );
    }

    println!("\n## Binary: limits\n");
    let x = [0.3, 4.0, -2.5, 1.7];
    let single = KerrSchild::kerr(1.0, 0.6);
    let pair = SuperposedKerrSchild::new(vec![
        Hole::at_rest(1.0, 0.6, [0.0; 3]),
        Hole::at_rest(0.0, 0.0, [30.0, 0.0, 0.0]),
    ]);
    use grkit_metric::metric::Metric;
    let g1: [[f64; 4]; 4] = single.components(&x);
    let g2: [[f64; 4]; 4] = pair.components(&x);
    println!("m2 = 0 components identical: {}", g1 == g2);
    let boosted = SuperposedKerrSchild::new(vec![Hole {
        m: 1.0,
        a: 0.7,
        path: grkit_methods::binary::Worldline::Inertial {
            z0: [1.0, -2.0, 0.5],
            v: [0.3, -0.4, 0.2],
        },
    }]);
    for p in [[0.0, 6.0, 3.0, 2.0], [5.0, -4.0, 1.0, -3.0]] {
        println!(
            "boosted single hole residual at {p:?}: {:.3e}",
            vacuum_residual(&boosted, &p)
        );
    }
    println!("\n## Binary: vacuum residual vs separation (equal masses, a = 0.5 each)\n");
    println!("| d/M | static: midpoint | static: near hole 1 (r=5) | Kepler: near hole 1 (r=5) |");
    println!("|---|---|---|---|");
    for d in [10.0, 20.0, 40.0, 80.0, 160.0, 320.0] {
        let st = SuperposedKerrSchild::static_pair(0.5, 0.25, 0.5, 0.25, d);
        let kp = SuperposedKerrSchild::kepler_pair(0.5, 0.25, 0.5, 0.25, d, 0.0);
        let z1 = -d / 2.0;
        let mid = [0.0, 0.0, 0.0, 0.0];
        let near = [0.0, z1 + 3.0, 2.0, 3.4641016151377544];
        let (zk, _) = kp.holes[0].path.state(0.0f64);
        let nk = [0.0, zk[0] + 3.0, zk[1] + 2.0, 3.4641016151377544];
        println!(
            "| {d} | {:.4e} | {:.4e} | {:.4e} |",
            vacuum_residual(&st, &mid),
            vacuum_residual(&st, &near),
            vacuum_residual(&kp, &nk)
        );
    }
    let opts = Options {
        rtol: 1e-13,
        atol: 1e-15,
        ..Options::default()
    };
    println!("\n## Binary: launch check (single hole through the Cartesian ray routine)\n");
    for b in [10.0, 40.0] {
        let s1 = scatter(&KerrSchild::kerr(1.0, 0.0), b, 1e6, opts, |_| false);
        let cf = Schwarzschild::new(1.0).deflection(b);
        println!(
            "b {b}: Kerr-Schild ray {:.13} vs closed form {cf:.13}, diff {:.2e}, null drift {:.1e}",
            s1.in_plane,
            s1.in_plane - cf,
            s1.norm_drift
        );
    }
    println!("\n## Binary: far ray (impact B) past a static pair (d = 20 M, 0.5 M each) vs Schwarzschild of 1 M\n");
    println!("| B/M | α exact | α pair − α exact | × B⁴/M⁴ |");
    println!("|---|---|---|---|");
    let pair = SuperposedKerrSchild::static_pair(0.5, 0.0, 0.5, 0.0, 20.0);
    let one = KerrSchild::kerr(1.0, 0.0);
    for bb in [100.0, 200.0, 400.0, 800.0, 1600.0] {
        let a = scatter(&pair, bb, 1e7, opts, |x| pair.inside_a_hole(x));
        let e = scatter(&one, bb, 1e7, opts, |_| false);
        let dd = a.in_plane - e.in_plane;
        println!(
            "| {bb} | {:.6e} | {dd:.4e} | {:.3} |",
            e.in_plane,
            dd * bb.powi(4)
        );
    }
    println!("\n## Binary: ray near hole 1 (m = 1, a = 0.5, b = 10 M, from x = −200 M to +200 M), hole 2 (m = 1) at (0, 0, d)\n");
    println!("| d/M | Δα in plane | Δα out of plane | |Δα|/α₁ | |Δα|/α₁ × d/m₂ | hole 2 alone, out of plane |");
    println!("|---|---|---|---|---|---|");
    let h1 = KerrSchild::kerr(1.0, 0.5);
    let e = scatter(&h1, 10.0, 200.0, opts, |_| false);
    for d in [500.0, 1000.0, 2000.0, 4000.0, 8000.0, 16000.0] {
        let bin = SuperposedKerrSchild::new(vec![
            Hole::at_rest(1.0, 0.5, [0.0; 3]),
            Hole::at_rest(1.0, 0.0, [0.0, 0.0, d]),
        ]);
        let a = scatter(&bin, 10.0, 200.0, opts, |x| bin.inside_a_hole(x));
        let alone = SuperposedKerrSchild::new(vec![Hole::at_rest(1.0, 0.0, [0.0, 0.0, d])]);
        let t = scatter(&alone, 10.0, 200.0, opts, |_| false);
        let (di, dz) = (a.in_plane - e.in_plane, a.out_of_plane - e.out_of_plane);
        let r = di.hypot(dz) / e.in_plane;
        println!(
            "| {d} | {di:.4e} | {dz:.4e} | {r:.3e} | {:.3} | {:.3e} |",
            r * d,
            t.out_of_plane
        );
    }
}
