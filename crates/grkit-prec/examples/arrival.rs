//! Answer one Schwarzschild arrival question with every number type, for checking against an outside oracle.
//!
//! `cargo run --release -p grkit-prec --example arrival -- <r1 m> <r1 e> <r2 m> <r2 e> <tick log2> <n>`
//! (r = m · 2^e in units of M). Prints one line per type: name, answer (yes, no or undecided).

use grkit_prec::decide::escalate;
use grkit_prec::problems::{arrived, Arrival};
use grkit_prec::{Ball, BigF, Dd, Iv, Scalar};

fn show<S: Scalar>(c: &Arrival) {
    let a = match arrived::<S>(c) {
        Some(true) => "yes",
        Some(false) => "no",
        None => "undecided",
    };
    println!("{} {a}", S::name());
}

fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect();
    assert_eq!(v.len(), 6, "usage: r1m r1e r2m r2e tick_log2 n");
    let c = Arrival {
        r1: (v[0].parse().unwrap(), v[1].parse().unwrap()),
        r2: (v[2].parse().unwrap(), v[3].parse().unwrap()),
        tick_log2: v[4].parse().unwrap(),
        n: v[5].parse().unwrap(),
    };
    show::<f32>(&c);
    show::<f64>(&c);
    show::<Dd>(&c);
    show::<BigF<4>>(&c);
    show::<Iv>(&c);
    show::<Ball<4>>(&c);
    show::<Ball<8>>(&c);
    show::<Ball<16>>(&c);
    let (b, rung) = escalate(&c);
    println!("escalate {} {rung:?}", if b { "yes" } else { "no" });
}
