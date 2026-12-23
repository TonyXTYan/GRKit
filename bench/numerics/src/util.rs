//! Random numbers, summary statistics and MPFR shorthand.

/// Marsaglia's xorshift64, so every run draws the same cases.
pub struct Rng(pub u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut r = Rng(88172645463325252 ^ seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
        for _ in 0..50 {
            r.u();
        }
        r
    }
    /// Uniform on [0, 1).
    pub fn u(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn r(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.u()
    }
    /// Log-uniform between `10^a` and `10^b`.
    pub fn lg(&mut self, a: f64, b: f64) -> f64 {
        libm::pow(10.0, self.r(a, b))
    }
}

/// Evaluation counts and errors of one method on one family of cases.
#[derive(Default, Clone)]
pub struct Tally {
    pub evals: Vec<u32>,
    pub errs: Vec<f64>,
    pub wrong: u64,
}
impl Tally {
    pub fn mean(&self) -> f64 {
        self.evals.iter().map(|&x| x as f64).sum::<f64>() / self.evals.len().max(1) as f64
    }
    pub fn max(&self) -> u32 {
        self.evals.iter().copied().max().unwrap_or(0)
    }
    /// The `q` quantile of the evaluation count.
    pub fn q(&self, q: f64) -> u32 {
        let mut v = self.evals.clone();
        v.sort_unstable();
        v[((v.len() - 1) as f64 * q) as usize]
    }
    pub fn err_max(&self) -> f64 {
        self.errs.iter().copied().fold(
            0.0,
            |a, b| if b.is_nan() { f64::INFINITY } else { a.max(b) },
        )
    }
    pub fn err_med(&self) -> f64 {
        let mut v = self.errs.clone();
        if v.is_empty() {
            return f64::NAN;
        }
        v.sort_by(|a, b| a.total_cmp(b));
        v[v.len() / 2]
    }
    pub fn merge(&mut self, o: Tally) {
        self.evals.extend(o.evals);
        self.errs.extend(o.errs);
        self.wrong += o.wrong;
    }
}

pub type Mp = rug::Float;
pub fn mp(p: u32, x: f64) -> Mp {
    Mp::with_val(p, x)
}
