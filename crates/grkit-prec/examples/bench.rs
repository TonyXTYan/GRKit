//! Benchmark every number type on the same problems.
//!
//! `cargo run --release -p grkit-prec --example bench [--features mpfr,arb] [-- quick]`
//!
//! Prints markdown tables and a final determinism hash over every pure-Rust result. Run it twice, and under
//! `wasm32-wasip1`, and compare the hashes.

use grkit_prec::cells::{CellPos, Fixed};
use grkit_prec::decide::{escalate, Rung};
use grkit_prec::problems::{
    arrival_ticks, kerr_constraints, kerr_initial, kerr_rk4, Arrival, KState, ORBIT,
};
use grkit_prec::{Ball, BigF, Dd, Fnv, Iv, Scalar};
use std::hint::black_box;
use std::time::Instant;

/// A tiny deterministic generator (SplitMix64), so every platform builds the same cases.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn ns(t: Instant, n: usize) -> f64 {
    t.elapsed().as_nanos() as f64 / n as f64
}

// ---------- 1. operation costs ----------

type BinOp<S> = dyn Fn(&S, &S) -> S;

fn ops<S: Scalar>(k: usize) -> [f64; 5] {
    let x = S::from_f64(1.234_567_890_123);
    let y = S::from_f64(0.678_901_234_567);
    let mut out = [0.0; 5];
    let fs: [&BinOp<S>; 5] = [
        &|a, b| a.add(b),
        &|a, b| a.mul(b),
        &|a, b| a.div(b),
        &|a, _| a.sqrt(),
        &|a, _| a.ln(),
    ];
    for (i, f) in fs.iter().enumerate() {
        let t = Instant::now();
        for _ in 0..k {
            black_box(f(black_box(&x), black_box(&y)));
        }
        out[i] = ns(t, k);
    }
    out
}

fn ops_row<S: Scalar>(k: usize) {
    let o = ops::<S>(k);
    println!(
        "| {} | {:.1} | {:.1} | {:.1} | {:.1} | {:.1} |",
        S::name(),
        o[0],
        o[1],
        o[2],
        o[3],
        o[4]
    );
}

// ---------- 2. Schwarzschild arrival ----------

const TICK_LOG2: i32 = -20;

fn easy_cases(rng: &mut Rng, n: usize) -> Vec<Arrival> {
    (0..n)
        .map(|_| {
            let r1 = (20 + rng.below(400) as i128, -3);
            let r2 = ((r1.0 * 128) + 1 + rng.below(60_000) as i128 * 16, -10);
            let mut c = Arrival {
                r1,
                r2,
                tick_log2: TICK_LOG2,
                n: 0,
            };
            let v: f64 = arrival_ticks(&c);
            c.n = v.floor() as i64 + rng.below(2001) as i64 - 1000;
            c
        })
        .collect()
}

/// Pairs of cases on either side of a tick, with `r2 = m · 2^−frac_bits`, found by bisection in 512-bit balls.
fn hard_cases(rng: &mut Rng, frac_bits: i32, pairs: usize) -> Vec<(Arrival, bool)> {
    let mut out = vec![];
    for _ in 0..pairs {
        let r1 = (20 + rng.below(400) as i128, -3);
        let x = 1 + rng.below(500) as i128;
        let guess = Arrival {
            r1,
            r2: (r1.0 + 8 * x, -3),
            tick_log2: TICK_LOG2,
            n: 0,
        };
        let n = arrival_ticks::<f64>(&guess).floor() as i64;
        let scale = 1i128 << frac_bits;
        let mut lo = ((r1.0 * scale) >> 3) + 1;
        let mut hi = ((r1.0 + 8 * (x + 100)) * scale) >> 3;
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            let c = Arrival {
                r1,
                r2: (mid, -frac_bits),
                tick_log2: TICK_LOG2,
                n,
            };
            match arrival_ticks::<Ball<16>>(&c).le_int(n) {
                Some(false) => hi = mid,
                _ => lo = mid,
            }
        }
        out.push((
            Arrival {
                r1,
                r2: (lo, -frac_bits),
                tick_log2: TICK_LOG2,
                n,
            },
            true,
        ));
        out.push((
            Arrival {
                r1,
                r2: (hi, -frac_bits),
                tick_log2: TICK_LOG2,
                n,
            },
            false,
        ));
    }
    out
}

struct Score {
    ns: f64,
    decided: usize,
    wrong: usize,
    total: usize,
}

fn score<S: Scalar>(cases: &[(Arrival, bool)], h: &mut Fnv, hash: bool) -> Score {
    let t = Instant::now();
    let ans: Vec<Option<bool>> = cases
        .iter()
        .map(|(c, _)| black_box(arrival_ticks::<S>(c)).le_int(c.n))
        .collect();
    let ns = ns(t, cases.len());
    let mut s = Score {
        ns,
        decided: 0,
        wrong: 0,
        total: cases.len(),
    };
    for (a, (_, truth)) in ans.iter().zip(cases) {
        if let Some(b) = a {
            s.decided += 1;
            if b != truth {
                s.wrong += 1;
            }
        }
        if hash {
            h.bytes(&[match a {
                None => 2,
                Some(b) => *b as u8,
            }]);
        }
    }
    if S::CERTIFIED {
        assert_eq!(s.wrong, 0, "{} gave a wrong certified answer", S::name());
    }
    s
}

fn score_row<S: Scalar>(sets: &[(&str, &[(Arrival, bool)])], h: &mut Fnv, hash: bool) {
    let mut row = format!("| {} |", S::name());
    for (_, cases) in sets {
        let s = score::<S>(cases, h, hash);
        row += &format!(
            " {:.0} | {:.0}% | {} |",
            s.ns,
            100.0 * s.decided as f64 / s.total as f64,
            s.wrong
        );
    }
    println!("{row}");
}

// ---------- 3. Kerr geodesic ----------

fn kerr_row<S: Scalar>(steps: usize, reference: &KState<BigF<16>>, h: &mut Fnv, hash: bool) {
    let mut y = kerr_initial::<S>(&ORBIT);
    let t0 = Instant::now();
    kerr_rk4(&ORBIT, &mut y, -7, steps);
    let per = ns(t0, steps);
    let err = |i: usize| -> f64 {
        let d = y[i].to_ref().sub_b(&reference[i].to_ref()).mid_f64().abs();
        let v = reference[i].to_f64().abs();
        if v > 0.0 {
            d / v
        } else {
            d
        }
    };
    let (cr, cz) = kerr_constraints(&ORBIT, &y);
    println!(
        "| {} | {:.0} | {:.1e} | {:.1e} | {:.1e} | {:.1e} | {:.1e} | {} |",
        S::name(),
        per,
        err(0),
        err(2),
        err(3),
        cr.to_f64().abs(),
        cz.to_f64().abs(),
        if S::CERTIFIED {
            certified_lifetime::<S>(steps)
        } else {
            "–".into()
        }
    );
    if hash {
        for v in &y {
            v.fingerprint(h);
        }
    }
}

/// How many steps a certified type keeps every radius below 10⁻⁶ of its value (checked every 25 steps).
fn certified_lifetime<S: Scalar>(steps: usize) -> String {
    let mut y = kerr_initial::<S>(&ORBIT);
    let mut done = 0;
    while done < steps {
        kerr_rk4(&ORBIT, &mut y, -7, 25);
        let ok = y.iter().take(4).all(|v| {
            let r = v.radius_f64();
            r.is_finite() && r <= 1e-6 * v.to_f64().abs().max(1.0)
        });
        if !ok {
            return format!("{done}");
        }
        done += 25;
    }
    format!("≥ {steps}")
}

// ---------- 4. positions ----------

fn cells_bench(n: i64, h: &mut Fnv) {
    let x0 = 1e20;
    let step = 1e-3;
    let exact = Fixed::from_f64(x0).add(&Fixed::from_f64(step).mul_i64(n));
    let errs = |v: Fixed| v.sub(&exact).to_f64().abs();

    let t = Instant::now();
    let mut f = black_box(x0);
    for _ in 0..n {
        f += black_box(step);
    }
    let tf = ns(t, n as usize);
    let ef = errs(Fixed::from_f64(f));

    let t = Instant::now();
    let mut d = Dd::new(black_box(x0));
    let sd = Dd::new(step);
    for _ in 0..n {
        d = d.add_dd(black_box(sd));
    }
    let td = ns(t, n as usize);
    let ed = errs(Fixed::from_f64(d.hi).add(&Fixed::from_f64(d.lo)));

    let t = Instant::now();
    let mut c = CellPos::new(black_box(x0));
    for _ in 0..n {
        c.add(black_box(step));
    }
    let tc = ns(t, n as usize);
    let ec = errs(c.to_fixed());

    let t = Instant::now();
    let mut x = Fixed::from_f64(black_box(x0));
    let sx = Fixed::from_f64(step);
    for _ in 0..n {
        x = x.add(black_box(&sx));
    }
    let tx = ns(t, n as usize);
    let ex = errs(x);

    println!("| f64 | {tf:.2} | {ef:.2e} |");
    println!("| dd | {td:.2} | {ed:.2e} |");
    println!("| cell (i128 + f64) | {tc:.2} | {ec:.2e} |");
    println!("| fixed (256-bit, 128 frac) | {tx:.2} | {ex:.2e} |");
    h.f64(f);
    d.fingerprint(h);
    h.bytes(&c.cell.to_le_bytes());
    h.f64(c.off);
}

fn main() {
    let quick = std::env::args().any(|a| a == "quick");
    let mut h = Fnv::default();
    println!(
        "# grkit-prec benchmark{}\n",
        if quick { " (quick)" } else { "" }
    );
    println!(
        "target: {}-{}\n",
        std::env::consts::ARCH,
        std::env::consts::OS
    );

    println!("## Cost per operation (ns)\n");
    println!("| type | add | mul | div | sqrt | ln |\n|---|---|---|---|---|---|");
    let k = if quick { 2_000 } else { 50_000 };
    ops_row::<f32>(k * 10);
    ops_row::<f64>(k * 10);
    ops_row::<Dd>(k * 10);
    ops_row::<Iv>(k * 10);
    ops_row::<BigF<4>>(k);
    ops_row::<Ball<4>>(k);
    ops_row::<Ball<8>>(k);
    ops_row::<Ball<16>>(k / 4);
    #[cfg(feature = "mpfr")]
    {
        ops_row::<grkit_prec::mpfr::MpIv<128>>(k);
        ops_row::<grkit_prec::mpfr::MpIv<512>>(k);
    }
    #[cfg(feature = "arb")]
    {
        ops_row::<grkit_prec::arb::ArbBall<128>>(k);
        ops_row::<grkit_prec::arb::ArbBall<512>>(k);
    }

    println!("\n## Schwarzschild arrival: has the light arrived by tick n?\n");
    let mut rng = Rng(0x5eed_2026_1217);
    let easy_n = if quick { 200 } else { 2_000 };
    let easy: Vec<(Arrival, bool)> = easy_cases(&mut rng, easy_n)
        .into_iter()
        .map(|c| {
            let truth = arrival_ticks::<Ball<16>>(&c)
                .le_int(c.n)
                .expect("easy cases decide at 512 bits");
            (c, truth)
        })
        .collect();
    let pairs = if quick { 2 } else { 10 };
    let frac_levels = [30, 50, 70, 90, 110];
    let hard: Vec<Vec<(Arrival, bool)>> = frac_levels
        .iter()
        .map(|&f| hard_cases(&mut rng, f, pairs))
        .collect();
    // The tick margin of each hard set, measured at 512 bits.
    print!("Hard sets: r2 has F fractional bits; the value sits this far from the tick (ticks, median): ");
    for (f, set) in frac_levels.iter().zip(&hard) {
        let mut m: Vec<f64> = set
            .iter()
            .map(|(c, _)| {
                arrival_ticks::<Ball<16>>(c)
                    .sub_b(&Ball::from_i64(c.n))
                    .mid_f64()
                    .abs()
            })
            .collect();
        m.sort_by(f64::total_cmp);
        print!("F={f}: {:.0e}; ", m[m.len() / 2]);
    }
    println!("\n");
    let mut sets: Vec<(&str, &[(Arrival, bool)])> = vec![("easy", &easy)];
    let names: Vec<String> = frac_levels.iter().map(|f| format!("F={f}")).collect();
    for (n, s) in names.iter().zip(&hard) {
        sets.push((n, s));
    }
    let mut head = "| type |".to_string();
    let mut rule = "|---|".to_string();
    for (n, _) in &sets {
        head += &format!(" {n} ns | {n} decided | {n} wrong |");
        rule += "---|---|---|";
    }
    println!("{head}\n{rule}");
    score_row::<f32>(&sets, &mut h, true);
    score_row::<f64>(&sets, &mut h, true);
    score_row::<Dd>(&sets, &mut h, true);
    score_row::<BigF<4>>(&sets, &mut h, true);
    score_row::<Iv>(&sets, &mut h, true);
    score_row::<Ball<4>>(&sets, &mut h, true);
    score_row::<Ball<8>>(&sets, &mut h, true);
    score_row::<Ball<16>>(&sets, &mut h, true);
    #[cfg(feature = "mpfr")]
    {
        score_row::<grkit_prec::mpfr::MpIv<128>>(&sets, &mut h, false);
        score_row::<grkit_prec::mpfr::MpIv<512>>(&sets, &mut h, false);
    }
    #[cfg(feature = "arb")]
    {
        score_row::<grkit_prec::arb::ArbBall<128>>(&sets, &mut h, false);
        score_row::<grkit_prec::arb::ArbBall<512>>(&sets, &mut h, false);
    }

    println!("\nEscalation (iv64 → ball128 → ball256 → ball512 → tie rule):\n");
    println!("| set | ns per case | iv64 | ball128 | ball256 | ball512 | tie rule | wrong |\n|---|---|---|---|---|---|---|---|");
    for (n, cases) in &sets {
        let t = Instant::now();
        let res: Vec<(bool, Rung)> = cases.iter().map(|(c, _)| escalate(c)).collect();
        let per = ns(t, cases.len());
        let count = |r: Rung| res.iter().filter(|x| x.1 == r).count();
        let wrong = res
            .iter()
            .zip(cases.iter())
            .filter(|(a, (_, t))| a.0 != *t)
            .count();
        println!(
            "| {n} | {per:.0} | {} | {} | {} | {} | {} | {wrong} |",
            count(Rung::Iv64),
            count(Rung::Ball128),
            count(Rung::Ball256),
            count(Rung::Ball512),
            count(Rung::TieRule)
        );
        for (a, _) in &res {
            h.bytes(&[*a as u8]);
        }
    }

    let steps = if quick { 1_000 } else { 20_000 };
    println!(
        "\n## Kerr geodesic: a = 0.9, r in [6, 10], 60° inclination, RK4 in Mino time, h = 2^-7, {steps} steps \
         ({:.0} radial periods)\n",
        steps as f64 / 128.0 / grkit_prec::problems::ORBIT_RADIAL_PERIOD
    );
    let mut reference = kerr_initial::<BigF<16>>(&ORBIT);
    let t = Instant::now();
    kerr_rk4(&ORBIT, &mut reference, -7, steps);
    let ref_ns = ns(t, steps);
    println!("| type | ns/step | r error | t error | φ error | pr²−R | pz²−Z | steps certified |\n|---|---|---|---|---|---|---|---|");
    kerr_row::<f32>(steps, &reference, &mut h, true);
    kerr_row::<f64>(steps, &reference, &mut h, true);
    kerr_row::<Dd>(steps, &reference, &mut h, true);
    kerr_row::<BigF<4>>(steps, &reference, &mut h, true);
    kerr_row::<BigF<8>>(steps, &reference, &mut h, true);
    println!(
        "| bigf512 (reference) | {ref_ns:.0} | 0 | 0 | 0 | {:.1e} | {:.1e} | – |",
        kerr_constraints(&ORBIT, &reference).0.to_f64().abs(),
        kerr_constraints(&ORBIT, &reference).1.to_f64().abs(),
    );
    for v in &reference {
        v.fingerprint(&mut h);
    }
    kerr_row::<Iv>(steps, &reference, &mut h, true);
    kerr_row::<Ball<4>>(steps, &reference, &mut h, true);
    kerr_row::<Ball<8>>(steps, &reference, &mut h, true);
    kerr_row::<Ball<16>>(steps, &reference, &mut h, true);
    #[cfg(feature = "mpfr")]
    {
        kerr_row::<grkit_prec::mpfr::MpIv<128>>(steps, &reference, &mut h, false);
        kerr_row::<grkit_prec::mpfr::MpIv<512>>(steps, &reference, &mut h, false);
    }
    #[cfg(feature = "arb")]
    {
        kerr_row::<grkit_prec::arb::ArbBall<128>>(steps, &reference, &mut h, false);
        kerr_row::<grkit_prec::arb::ArbBall<512>>(steps, &reference, &mut h, false);
    }
    println!(
        "\nErrors are relative to the 512-bit big float run with the same steps, so they measure arithmetic, not RK4 \
         truncation (the constraint columns show the truncation: the same for every type with enough bits). A NaN \
         error means the type lost the value. MPFR and Arb rows are read out through f64, so their errors cannot \
         show below about 1e-17. \"Steps certified\" is how long every radius stays below 1e-6 of its value.\n"
    );

    let n = if quick { 100_000 } else { 10_000_000 };
    println!("\n## Positions: start at 1e20, add 1e-3 {n} times\n");
    println!("| type | ns/step | absolute error |\n|---|---|---|");
    cells_bench(n, &mut h);

    println!("\ndeterminism hash (pure-Rust results): {:016x}", h.0);
}
