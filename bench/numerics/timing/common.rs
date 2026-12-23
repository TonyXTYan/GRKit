use std::{hint::black_box, time::Instant};
pub struct Rng(pub u64);
impl Rng {
    pub fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn r(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.u()
    }
}
/// ns per case: the best of rounds of at least 60 ms each
pub fn bench<C, T>(name: &str, cases: &[C], f: impl Fn(&C) -> T) {
    let mut best = f64::INFINITY;
    for _ in 0..5 {
        let (t, mut n) = (Instant::now(), 0usize);
        while t.elapsed().as_millis() < 60 {
            for c in cases {
                black_box(f(black_box(c)));
            }
            n += cases.len();
        }
        best = best.min(t.elapsed().as_nanos() as f64 / n as f64);
    }
    println!("{name}\t{best:.1}");
}
