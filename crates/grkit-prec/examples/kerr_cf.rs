//! Closed-form Kerr orbit: cost per evaluation, and certified bits after up to 10^30 radial periods.
//!
//! `cargo run --release -p grkit-prec --example kerr_cf`

use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::ORBIT;
use grkit_prec::real::Real;
use grkit_prec::{Ball, Fnv, Scalar};
use std::time::Instant;

fn timing<S: Real>(label: &str) {
    let t0 = Instant::now();
    let cf = KerrCf::<S>::new(&ORBIT);
    let build = t0.elapsed().as_secs_f64();
    let lams: Vec<f64> = (0..20).map(|i| 0.37 + 1.13 * i as f64).collect();
    let reps = if S::bits() < 100 { 2000 } else { 4 };
    let t1 = Instant::now();
    let mut sink = 0.0;
    for _ in 0..reps {
        for &l in &lams {
            let x = cf.at(&S::from_f64(l));
            sink += x[2].to_f64();
        }
    }
    let per = t1.elapsed().as_secs_f64() / (reps * lams.len()) as f64;
    println!(
        "| {label} | {:.2} ms | {} | (checksum {:.6e}) |",
        build * 1e3,
        if per < 1e-3 {
            format!("{:.1} µs", per * 1e6)
        } else {
            format!("{:.2} ms", per * 1e3)
        },
        sink / reps as f64
    );
}

fn bits_table() {
    let c4 = KerrCf::<Ball<4>>::new(&ORBIT);
    let c8 = KerrCf::<Ball<8>>::new(&ORBIT);
    let c16 = KerrCf::<Ball<16>>::new(&ORBIT);
    let cf = KerrCf::<f64>::new(&ORBIT);
    let per16 = c16.radial_period();
    let tper = c16.mean_dt_dlambda().mul_b(&per16);
    println!(
        "\nRadial Mino period Λ_r = {:.15}, coordinate time per radial period = {:.12} M\n",
        per16.mid_f64(),
        tper.mid_f64()
    );
    println!("| radial periods n | t at λ = nΛ_r + 0.3 (M) | bits r, t (ball128) | bits r, t (ball256) | bits r, t (ball512) | f64 closed form: error in r, in t |");
    println!("|---|---|---|---|---|---|");
    for k in [0u32, 3, 6, 9, 12, 15, 20, 25, 30] {
        let n = 10i128.pow(k);
        let lam16 = per16
            .mul_b(&Ball::from_dyadic(n, 0))
            .add_b(&Ball::from_f64(0.3));
        let lam8 = c8
            .radial_period()
            .mul_b(&Ball::from_dyadic(n, 0))
            .add_b(&Ball::from_f64(0.3));
        let lam4 = c4
            .radial_period()
            .mul_b(&Ball::from_dyadic(n, 0))
            .add_b(&Ball::from_f64(0.3));
        let x16 = c16.at(&lam16);
        let x8 = c8.at(&lam8);
        let x4 = c4.at(&lam4);
        let lf = n as f64 * cf.radial_period() + 0.3;
        let xf = cf.at(&lf);
        let er = (xf[0] - x16[0].mid_f64()).abs();
        let et = (xf[2] - x16[2].mid_f64()).abs() / x16[2].mid_f64().abs();
        let b = |x: &Ball<16>| x.rel_bits();
        let fmt = |r: f64, t: f64| {
            let f = |v: f64| {
                if v.is_finite() && v > 0.0 {
                    format!("{v:.0}")
                } else {
                    "lost".into()
                }
            };
            format!("{}, {}", f(r), f(t))
        };
        println!(
            "| 10^{k} | {:.3e} | {} | {} | {} | {:.1e}, {:.1e} (rel.) |",
            x16[2].mid_f64(),
            fmt(x4[0].rel_bits(), x4[2].rel_bits()),
            fmt(x8[0].rel_bits(), x8[2].rel_bits()),
            fmt(b(&x16[0]), b(&x16[2])),
            er,
            et
        );
    }
}

fn main() {
    println!("| type | build (roots, complete integrals) | one evaluation of r, z, t, φ | |");
    println!("|---|---|---|---|");
    timing::<f64>("f64");
    timing::<Ball<4>>("ball128");
    timing::<Ball<8>>("ball256");
    timing::<Ball<16>>("ball512");
    bits_table();
    // Determinism: hash of the exact stored balls and f64 values at a few times.
    let mut h = Fnv::default();
    let c8 = KerrCf::<Ball<8>>::new(&ORBIT);
    let cf = KerrCf::<f64>::new(&ORBIT);
    for l in [0.3, 17.5, 1.0e9] {
        for v in c8.at(&Ball::from_f64(l)) {
            v.fingerprint(&mut h);
        }
        for v in cf.at(&l) {
            v.fingerprint(&mut h);
        }
    }
    println!("\ndeterminism hash {:016x}", h.0);
}
