//! Elliptic integrals and the Jacobi function `sn`, written once over [`Real`], so the same code gives a fast
//! `f64` value and a certified ball.
//!
//! # Carlson integrals (DLMF 19.16)
//!
//! `R_F`, `R_J` (and `R_D = R_J(x, y, z, z)`) by Carlson's duplication (DLMF 19.26.18–21, Carlson 1995):
//!
//! - `R_F(x, y, z) = R_F(x', y', z')` with `x' = (x + λ)/4`, `λ = √x√y + √y√z + √z√x`;
//! - `R_J(x, y, z, p) = R_J(x', y', z', p')/4 + 3 R_C(α², β²)`, `α = p(√x + √y + √z) + √(xyz)`, `β = √p (p + λ)`.
//!
//! The differences between the arguments shrink by 4 each step. After a few steps the rest is the Dirichlet
//! average series (Carlson 1977, *Special Functions of Applied Mathematics*, ch. 5–6; DLMF 19.19): with any
//! `A > 0` and `X_i = 1 − x_i/A`,
//!
//! - `R_F = A^(−1/2) Σ_N T_N/(2N+1)`, weights `b = (½, ½, ½)`;
//! - `R_J = A^(−3/2) Σ_N 3T_N/(2N+3)`, weights `b = (½, ½, ½, 1)`;
//!
//! where `Σ_N T_N t^N = Π (1 − X_i t)^(−b_i)`, so `N T_N = Σ_{k=1..N} s_k T_(N−k)` with `s_k = Σ b_i X_i^k`.
//! Each `T_N` is a positive-weight average of monomials of degree `N`, so `|T_N| ≤ ε^N (c)_N/N!` with
//! `ε = max |X_i|`, `c = Σ b_i`. That bounds the tail after degree `K`: `2ε^(K+1)` for `R_F` and
//! `2(K+2)ε^(K+1)` for `R_J` (both for `ε ≤ 1/4`). `A` is an exact number (the midpoint of the weighted mean), so
//! every `X_i` encloses its true value and the result is certified. Duplication runs until `ε ≈ 2^−t` with
//! `t ∝ bits^(2/3)`, which balances the steps against the `O(K²)` series (`checks/series.py` in
//! `.ai/sessions/2026-12-17-claude-carlson-series/` tests the series and both tail bounds in mpmath).
//!
//! `R_C(x, y) = x^(−1/2) g(t)`, `t = (y − x)/x`, with `g(t) = Σ (−t)^k/(2k+1)` for `|t| ≤ 1/64` (tail
//! `≤ 2|t|^(K+1)`), `atan(√t)/√t` for `t > 0` and `atanh(√−t)/√−t` for `−1 < t < 0` (DLMF 19.2.17–19).
//!
//! # Complete integrals (DLMF 19.8)
//!
//! `K(m)` and `E(m)` together by the arithmetic-geometric mean: `a₀ = 1`, `b₀ = √(1 − m)`, `aₙ = ½(aₙ₋₁ + bₙ₋₁)`,
//! `bₙ = √(aₙ₋₁ bₙ₋₁)`, `cₙ = ½(aₙ₋₁ − bₙ₋₁)`, and with `M` the common limit
//!
//! ```text
//! K = π/(2M),   E = K (1 − Σ_{n≥0} 2^(n−1) cₙ²),   c₀² = m.
//! ```
//!
//! The gap is squared at each step, so 512 bits take about nine. Stopped at level `n`, with `t = cₙ²/aₙ`:
//!
//! - `aₙ² − bₙ² = cₙ²` and `bₙ ≤ M ≤ aₙ`, so `|M − aₙ| ≤ cₙ²/(aₙ + bₙ) ≤ t`;
//! - `c_(k+1) = c_k²/(4a_(k+1))`, and `c_k ≤ a_k ≤ 2a_(k+1)`, so `c_(k+1) ≤ ½c_k` and the terms left halve at least:
//!   their sum is at most twice the first, `2ⁿ c_(n+1)²`; with `a_(n+1) ≥ ½aₙ`, `c_(n+1) ≤ ½t`, so it is at most
//!   `2^(n−1) t²`.
//!
//! Both bounds are added to the enclosures.
//!
//! # Jacobi `sn` (DLMF 22.2.4)
//!
//! `sn(u | m) = (θ₃(0)/θ₂(0)) · θ₁(v)/θ₄(v)` with `v = πu/(2K)` and nome `q = exp(−πK'/K)`. The `q^(1/4)` factors
//! cancel, leaving `Σ(−1)^n q^(n(n+1)) sin((2n+1)v) / Σ q^(n(n+1))` times `θ₃(0)/θ₄(v)`. Each series is cut at
//! `N` terms with its tail bounded by `q^((N+1)(N+2))/(1 − q)` (the `θ₁`, `θ₂` sums) or `2q^((N+1)²)/(1 − q)`
//! (the `θ₃`, `θ₄` sums). Good for `q` well below 1 (moderate `m`); as `m → 1` the series slows (inferred, not
//! tested beyond `m ≈ 0.5`).

use crate::real::Real;

/// `log2` of an upper bound on `max |X_i|`, `X_i = 1 − x_i/A` (as an `f64` estimate, used only to choose the step
/// count and series length; the certified tail uses [`eps_up`]).
fn eps_log2<S: Real>(xs: &[&S], a: &S) -> f64 {
    let mut e = f64::NEG_INFINITY;
    for x in xs {
        let v = S::from_i128(1).sub(&x.div(a)).abs_up().to_f64();
        if v.is_nan() {
            return f64::INFINITY;
        }
        e = e.max(libm::log2(v));
    }
    e
}

/// An exact value `≥ |X_i|` for every `i` and every point of the enclosures.
fn eps_up<S: Real>(xs: &[S]) -> S {
    let mut h = xs[0].abs_up();
    for x in &xs[1..] {
        h = h.hull(&x.abs_up());
    }
    h.abs_up()
}

/// Duplicate until `max |X_i| ≤ 2^−target` (balancing duplication steps against the `O(K²)` series), then
/// return the series length `K` with `(K+1)·(−log2 ε) ≥ bits + 16`.
fn series_len<S: Real>(log2_eps: f64) -> usize {
    let t = (-log2_eps).clamp(2.0, S::bits() as f64 + 16.0);
    ((S::bits() as f64 + 16.0) / t).ceil() as usize
}

fn target<S: Real>(c: f64) -> f64 {
    let b = S::bits() as f64;
    libm::cbrt(2.0 * b * b / c).max(2.0)
}

/// `Σ_{N≤K} T_N c_N` for the Dirichlet average `Σ T_N t^N = Π (1 − X_i t)^(−b_i)`, `b_i = 1/2` (or `1` for the
/// last when `last_one`), using `N T_N = Σ_{k=1..N} s_k T_(N−k)`, `s_k = Σ b_i X_i^k`.
fn dirichlet<S: Real>(xs: &[S], last_one: bool, k_max: usize, c: impl Fn(&S, u64) -> S) -> S {
    let n = xs.len();
    let mut pw: Vec<S> = xs.to_vec();
    let mut s = Vec::with_capacity(k_max + 1);
    s.push(S::from_i128(0));
    for k in 1..=k_max {
        if k > 1 {
            for i in 0..n {
                pw[i] = pw[i].mul(&xs[i]);
            }
        }
        let mut h = S::from_i128(0);
        for p in &pw[..if last_one { n - 1 } else { n }] {
            h = h.add(p);
        }
        let mut sk = h.mul2(-1);
        if last_one {
            sk = sk.add(&pw[n - 1]);
        }
        s.push(sk);
    }
    let mut t = vec![S::from_i128(1)];
    let mut sum = c(&t[0], 0);
    for nn in 1..=k_max {
        let mut acc = S::from_i128(0);
        for k in 1..=nn {
            acc = acc.add(&s[k].mul(&t[nn - k]));
        }
        let tn = acc.div_u(nn as u64);
        sum = sum.add(&c(&tn, nn as u64));
        t.push(tn);
    }
    sum
}

/// Relative cost of one duplication step against one multiplication in the series (tuned by benchmark).
const RF_STEP_COST: f64 = 12.0;
const RJ_STEP_COST: f64 = 60.0;

/// Carlson's `R_F(x, y, z)`, all arguments `≥ 0`, at most one zero.
pub fn rf<S: Real>(x: &S, y: &S, z: &S) -> S {
    let (mut x, mut y, mut z) = (x.clone(), y.clone(), z.clone());
    let tgt = target::<S>(RF_STEP_COST);
    let mut a;
    let mut le;
    let mut guard = 0;
    loop {
        a = x.add(&y).add(&z).div_u(3).mid();
        le = eps_log2(&[&x, &y, &z], &a);
        if (le <= -tgt && le < -2.0) || guard > 4 * S::bits() {
            break;
        }
        guard += 1;
        let (sx, sy, sz) = (x.sqrt0(), y.sqrt0(), z.sqrt0());
        let lam = sx.mul(&sy).add(&sy.mul(&sz)).add(&sz.mul(&sx));
        x = x.add(&lam).mul2(-2);
        y = y.add(&lam).mul2(-2);
        z = z.add(&lam).mul2(-2);
    }
    let one = S::from_i128(1);
    let xs = [
        one.sub(&x.div(&a)),
        one.sub(&y.div(&a)),
        one.sub(&z.div(&a)),
    ];
    let k = series_len::<S>(le);
    let eps = eps_up(&xs);
    let sum = dirichlet(&xs, false, k, |t, n| t.div_u(2 * n + 1));
    // Tail: |T_N| ≤ ε^N (3/2)_N/N!, so |T_N/(2N+1)| ≤ ε^N and Σ_{N>K} ≤ ε^(K+1)/(1 − ε) ≤ 2ε^(K+1) (ε ≤ 1/4).
    let tail = powu(&eps, k as u64 + 1).mul2(1);
    sum.inflate(&tail).div(&a.sqrt())
}

/// Carlson's `R_J(x, y, z, p)`, `x, y, z ≥ 0` (at most one zero), `p > 0`.
pub fn rj<S: Real>(x: &S, y: &S, z: &S, p: &S) -> S {
    let (mut x, mut y, mut z, mut p) = (x.clone(), y.clone(), z.clone(), p.clone());
    let mut sum = S::from_i128(0);
    let mut fac = S::from_i128(1);
    let three = S::from_i128(3);
    let tgt = target::<S>(RJ_STEP_COST);
    let mut a;
    let mut le;
    let mut guard = 0;
    loop {
        a = x.add(&y).add(&z).add(&p.mul2(1)).div_u(5).mid();
        le = eps_log2(&[&x, &y, &z, &p], &a);
        if (le <= -tgt && le < -2.0) || guard > 4 * S::bits() {
            break;
        }
        guard += 1;
        let (sx, sy, sz, sp) = (x.sqrt0(), y.sqrt0(), z.sqrt0(), p.sqrt0());
        let lam = sx.mul(&sy).add(&sy.mul(&sz)).add(&sz.mul(&sx));
        let alpha = p.mul(&sx.add(&sy).add(&sz)).add(&sx.mul(&sy).mul(&sz));
        let beta = sp.mul(&p.add(&lam));
        let c = rc(&alpha.mul(&alpha), &beta.mul(&beta));
        sum = sum.add(&fac.mul(&three).mul(&c));
        x = x.add(&lam).mul2(-2);
        y = y.add(&lam).mul2(-2);
        z = z.add(&lam).mul2(-2);
        p = p.add(&lam).mul2(-2);
        fac = fac.mul2(-2);
    }
    let one = S::from_i128(1);
    let xs = [
        one.sub(&x.div(&a)),
        one.sub(&y.div(&a)),
        one.sub(&z.div(&a)),
        one.sub(&p.div(&a)),
    ];
    let k = series_len::<S>(le) + 1;
    let eps = eps_up(&xs);
    let ser = dirichlet(&xs, true, k, |t, n| t.mul(&three).div_u(2 * n + 3));
    // Tail: |T_N| ≤ ε^N (5/2)_N/N!, so |3T_N/(2N+3)| ≤ ε^N (3/2)_N/N! ≤ (N+1)ε^N, and
    // Σ_{N>K} (N+1)ε^N ≤ 2(K+2)ε^(K+1) for ε ≤ 1/4.
    let tail = powu(&eps, k as u64 + 1).mul(&S::from_i128(2 * (k as i128 + 2)));
    sum.add(&fac.mul(&ser.inflate(&tail)).div(&a.mul(&a.sqrt())))
}

/// `R_D(x, y, z) = R_J(x, y, z, z)`.
pub fn rd<S: Real>(x: &S, y: &S, z: &S) -> S {
    rj(x, y, z, z)
}

/// Carlson's `R_C(x, y)`, `x, y > 0`.
pub fn rc<S: Real>(x: &S, y: &S) -> S {
    let one = S::from_i128(1);
    let t = y.sub(x).div(x);
    let tf = t.to_f64();
    let g = if tf.abs() <= 1.0 / 64.0 {
        let ta = t.abs_up();
        let mut tk = one.clone();
        let mut pw = one.clone();
        let mut sum = one.clone();
        let stop = -(S::bits() as f64) - 8.0;
        for k in 1..4000u64 {
            pw = pw.mul(&t).neg();
            tk = tk.mul(&ta).abs_up();
            sum = sum.add(&pw.div_u(2 * k + 1));
            if libm::log2(tk.to_f64()) < stop || tk.to_f64() == 0.0 {
                break;
            }
        }
        // Tail Σ_{k>K} |t|^k/(2k+1) ≤ |t|^(K+1)/(1 − |t|) ≤ 2|t|^(K+1).
        sum.inflate(&tk.mul(&ta).mul2(1))
    } else if tf > 0.0 {
        let w = t.sqrt();
        w.atan().div(&w)
    } else {
        let w = t.neg().sqrt();
        one.add(&w).div(&one.sub(&w)).ln().div(&w.mul2(1))
    };
    g.div(&x.sqrt())
}

/// The quantities of one parameter `m = k²`, `0 ≤ m < 1`: complete integrals, the nome and the theta series.
#[derive(Clone, Debug)]
pub struct Ell<S> {
    pub m: S,
    /// `K(m)`.
    pub k: S,
    /// `E(m)`.
    pub ec: S,
    /// `q = exp(−πK'/K)`.
    pub q: S,
    /// `π/(2K)`.
    pi_2k: S,
    qnn: Vec<S>,
    qn1: Vec<S>,
    th3: S,
    th2s: S,
    tail1: S,
    tail4: S,
}

/// Values at one point `p` with `|p| ≤ K`, shared by the incomplete integrals.
#[derive(Clone, Debug)]
pub struct At<S> {
    pub s: S,
    pub s2: S,
    pub c2: S,
    pub d2: S,
    /// `F(am p | m) = s R_F(c², d², 1)`.
    pub f: S,
}

fn powu<S: Real>(x: &S, mut e: u64) -> S {
    let mut base = x.clone();
    let mut acc = S::from_i128(1);
    while e > 0 {
        if e & 1 == 1 {
            acc = acc.mul(&base);
        }
        base = base.mul(&base);
        e >>= 1;
    }
    acc
}

/// `(M, Σ)` of the module's section on complete integrals for the parameter `m` with complement `m1`: `K = π/(2M)` and
/// `E = K (1 − Σ)`. `None` if the gap does not close, as when `m1` cannot be told from 0.
fn agm<S: Real>(m: &S, m1: &S) -> Option<(S, S)> {
    let (mut a, mut b) = (S::from_i128(1), m1.sqrt0());
    let mut sum = m.mul2(-1);
    // the first step takes 1 and √m1 to within a factor of √√m1, so even 2^−3000 needs only a few more than usual
    for n in 1..64 {
        let c2 = {
            let c = a.sub(&b).mul2(-1);
            c.mul(&c)
        };
        let next = a.add(&b).mul2(-1);
        sum = sum.add(&c2.mul2(n - 1));
        let t = c2.abs_up().div(&next).abs_up();
        let size = libm::log2(t.to_f64());
        if size.is_nan() {
            return None;
        }
        // t is absolute and M may be small, so ask for more than the working bits by what M falls short of 1
        if size < libm::log2(next.to_f64()) - S::bits() as f64 - 4.0 || t.to_f64() == 0.0 {
            return Some((next.inflate(&t), sum.inflate(&t.mul(&t).mul2(n - 1))));
        }
        b = a.mul(&b).sqrt0();
        a = next;
    }
    None
}

impl<S: Real> Ell<S> {
    pub fn new(m: &S) -> Self {
        let one = S::from_i128(1);
        let zero = S::from_i128(0);
        let m1 = one.sub(m);
        let (mean, k, ec) = match agm(m, &m1) {
            Some((mean, sum)) => {
                let k = S::pi().div(&mean.mul2(1));
                let ec = k.mul(&one.sub(&sum));
                (Some(mean), k, ec)
            }
            None => {
                let k = rf(&zero, &m1, &one);
                let ec = k.sub(&m.div_u(3).mul(&rd(&zero, &m1, &one)));
                (None, k, ec)
            }
        };
        // m is exactly 0, not merely too small for an f64 (NaN is neither)
        let m_zero = m.to_f64() == 0.0 && m.radius_f64() == 0.0 && !m.pos() && !m.negv();
        let q = if m_zero {
            zero.clone()
        } else {
            // K'/K = M(1, √m1)/M(1, √m)
            let ratio = match (mean, agm(&m1, m)) {
                (Some(mean), Some((other, _))) => mean.div(&other),
                _ => rf(&zero, m, &one).div(&k),
            };
            S::pi().mul(&ratio).neg().exp()
        };
        let qf = q.to_f64();
        let n = if qf <= 0.0 {
            0
        } else {
            (libm::sqrt((S::bits() as f64 + 10.0) / -libm::log2(qf))).ceil() as usize + 1
        };
        let mut qnn = vec![one.clone()];
        let mut qn1 = vec![one.clone()];
        let mut qodd = q.clone(); // q^(2n+1)
        let mut qn = q.clone(); // q^(n+1)
        for i in 0..n {
            let next = qnn[i].mul(&qodd);
            qn1.push(next.mul(&qn));
            qnn.push(next);
            qodd = qodd.mul(&q).mul(&q);
            qn = qn.mul(&q);
        }
        let mut th3 = one.clone();
        let mut th2s = zero.clone();
        for i in 0..=n {
            if i > 0 {
                th3 = th3.add(&qnn[i].mul2(1));
            }
            th2s = th2s.add(&qn1[i]);
        }
        let qa = q.abs_up();
        let inv = one.div(&one.sub(&qa));
        let n1 = n as u64 + 1;
        let tail1 = powu(&qa, n1 * (n1 + 1)).mul(&inv);
        let tail4 = powu(&qa, n1 * n1).mul(&inv).mul2(1);
        Ell {
            m: m.clone(),
            pi_2k: S::pi().div(&k.mul2(1)),
            th3: th3.inflate(&tail4),
            th2s: th2s.inflate(&tail1),
            k,
            ec,
            q,
            qnn,
            qn1,
            tail1,
            tail4,
        }
    }

    /// `sn(u | m)` for any `u` (θ functions are periodic; `v` is reduced inside `sin`/`cos`).
    pub fn sn(&self, u: &S) -> S {
        let v = u.mul(&self.pi_2k);
        let (s1, c1) = v.sin_cos();
        let n = self.qnn.len() - 1;
        let (mut sk, mut ck) = (S::from_i128(0), S::from_i128(1));
        let mut num = S::from_i128(0);
        let mut den = S::from_i128(1);
        for k in 1..=2 * n + 1 {
            let s2 = sk.mul(&c1).add(&ck.mul(&s1));
            ck = ck.mul(&c1).sub(&sk.mul(&s1));
            sk = s2;
            if k % 2 == 1 {
                let i = (k - 1) / 2;
                let t = self.qn1[i].mul(&sk);
                num = if i % 2 == 0 { num.add(&t) } else { num.sub(&t) };
            } else {
                let i = k / 2;
                let t = self.qnn[i].mul(&ck).mul2(1);
                den = if i % 2 == 0 { den.add(&t) } else { den.sub(&t) };
            }
        }
        let num = num.inflate(&self.tail1);
        let den = den.inflate(&self.tail4);
        self.th3.div(&den).mul(&num.div(&self.th2s))
    }

    /// `u = 2K j + u'`: returns `j`, an exact point `p` with `|p| ≤ K` proven, and `d ≥ |u' − p|`. A function of
    /// `u'` with derivative bounded by `L` then lies within `L·d` of its value at `p`.
    pub fn reduce(&self, u: &S) -> (i128, S, S) {
        let two_k = self.k.mul2(1);
        let j = u.div(&two_k).round_i128().unwrap_or(0);
        let up = u.sub(&two_k.mul(&S::from_i128(j)));
        let mut p = up.mid();
        if !self.k.sub(&p.abs_up()).pos() {
            let shrink = S::from_i128(1).sub(&S::from_i128(1).mul2(8 - S::bits() as i32));
            let kp = self.k.mul(&shrink).mid();
            p = if p.to_f64() < 0.0 { kp.neg() } else { kp };
        }
        let d = up.sub(&p).abs_up();
        (j, p, d)
    }

    /// Shared values at a point `p` (`|p| ≤ K`).
    pub fn at(&self, p: &S) -> At<S> {
        let one = S::from_i128(1);
        let s = self.sn(p);
        let s2 = s.mul(&s);
        let c2 = one.sub(&s2);
        let d2 = one.sub(&self.m.mul(&s2));
        let f = s.mul(&rf(&c2, &d2, &one));
        At { s, s2, c2, d2, f }
    }

    /// `E(am p | m) = F − (m/3) s³ R_D(c², d², 1)`.
    pub fn e_inc(&self, a: &At<S>) -> S {
        let one = S::from_i128(1);
        let s3 = a.s.mul(&a.s2);
        a.f.sub(&self.m.div_u(3).mul(&s3).mul(&rd(&a.c2, &a.d2, &one)))
    }

    /// `Π(n; am p | m) = F + (n/3) s³ R_J(c², d², 1, 1 − n s²)`, `n < 1`.
    pub fn pi_inc(&self, a: &At<S>, n: &S) -> S {
        let one = S::from_i128(1);
        let s3 = a.s.mul(&a.s2);
        let p = one.sub(&n.mul(&a.s2));
        a.f.add(&n.div_u(3).mul(&s3).mul(&rj(&a.c2, &a.d2, &one, &p)))
    }

    /// Complete `Π(n | m) = K + (n/3) R_J(0, 1 − m, 1, 1 − n)`, `n < 1`.
    pub fn pi_c(&self, n: &S) -> S {
        let one = S::from_i128(1);
        let zero = S::from_i128(0);
        self.k.add(
            &n.div_u(3)
                .mul(&rj(&zero, &one.sub(&self.m), &one, &one.sub(n))),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Ball, Scalar};

    type B = Ball<8>;

    /// A parameter that is not 0 but far too small for an `f64` still has a nome, `q = m/16 + O(m²)`.
    #[test]
    fn a_tiny_parameter_has_a_nome() {
        for e in [-1070, -1080, -1200, -3000] {
            let m = B::from_dyadic(3, e);
            let l = Ell::new(&m);
            let ratio = l.q.div_b(&m.mul_2exp(-4)).sub_b(&B::from_i64(1));
            assert!(
                ratio.le_i64(1) == Some(true) && ratio.abs_up_mag().log2() < -200.0,
                "2^{e}"
            );
            // and sn(u | m) → sin u
            let u = B::from_f64(0.7);
            let d = l.sn(&u).sub_b(&u.sin_cos_b().0);
            assert!(
                d.abs_up_mag().log2() < -200.0,
                "2^{e}: {}",
                d.abs_up_mag().log2()
            );
        }
        assert!(Ell::new(&B::from_i64(0)).q.mid_f64() == 0.0);
        assert!(Ell::new(&B::nan()).q.mid_f64().is_nan());
        assert!(Ell::new(&0.0f64).q == 0.0 && Ell::new(&f64::NAN).q.is_nan());
    }

    /// The mean's `K` and `E` against Carlson's, enclosure against enclosure, from `m = 2^−3000` to `1 − 2^−200`; and
    /// Legendre's relation `E K' + E' K − K K' = π/2`, which mixes both ends.
    #[test]
    fn complete_integrals_by_the_mean_and_by_duplication() {
        let one = B::from_i64(1);
        let mut ms = vec![B::from_i64(0)];
        for e in [-3000, -1000, -200, -60, -20, -5, -1] {
            let small = B::from_dyadic(1, e);
            ms.push(one.sub_b(&small));
            ms.push(small);
        }
        let zero = B::from_i64(0);
        for m in &ms {
            let m1 = one.sub_b(m);
            let l = Ell::new(m);
            let near = |x: &B, y: &B| {
                let d = x.sub_b(y);
                !d.pos() && !d.negv() && d.abs_up_mag().log2() < -200.0
            };
            // 1 − 2^−1000 and nearer rounds to a ball about 1, where K is not finite
            if m1.radius_f64() == 0.0 && m1.pos() {
                let k = rf(&zero, &m1, &one);
                let ec = k.sub_b(&m.div_u(3).mul_b(&rd(&zero, &m1, &one)));
                assert!(near(&l.k, &k) && near(&l.ec, &ec), "{}", m.mid_f64());
            }
        }
        for m in [0.01, 0.3, 0.5, 0.97] {
            let m = B::from_f64(m);
            let (l, r) = (Ell::new(&m), Ell::new(&one.sub_b(&m)));
            let sum = l.ec.mul_b(&r.k).add_b(&r.ec.mul_b(&l.k));
            let d = sum.sub_b(&l.k.mul_b(&r.k)).sub_b(&B::pi().mul2(-1));
            assert!(!d.pos() && !d.negv() && d.abs_up_mag().log2() < -240.0);
        }
        // nothing certain is claimed at m = 1
        assert!(!Ell::new(&one).k.mid_f64().is_finite() || Ell::new(&one).k.radius_f64() > 1.0);
    }

    /// `round(v · 2^200)` in hex with a sign, as a 512-bit ball (the rounding is 2^−201).
    fn parse(tok: &str) -> Ball<16> {
        let (neg, hex) = tok.split_at(1);
        let mut b = Ball::<16>::from_i64(0);
        for ch in hex.chars() {
            let v = ch.to_digit(16).expect("hex") as i64;
            b = b.mul_b(&Ball::from_i64(16)).add_b(&Ball::from_i64(v));
        }
        let b = b.mul_2exp(-200);
        if neg == "-" {
            b.neg()
        } else {
            b
        }
    }

    /// The series after duplication holds 120-digit mpmath values (`elliprf`, `elliprj`) at awkward arguments:
    /// a zero, a tiny argument, `p` far from the others. Checked at 128, 256 and 512 bits.
    #[test]
    fn carlson_series_contains_mpmath_values() {
        let q = |n: i128, k: i32| Ball::<16>::from_dyadic(n, k);
        let cases: [([Ball<16>; 4], bool, &str); 5] = [
            (
                [q(0, 0), q(5, -3), q(1, 0), q(1, 0)],
                false,
                "+1c2b4a33ceb0a32dc43c86206fbbf3a57a083a742cfdec2c6b5",
            ),
            (
                [q(1, -20), q(1, -1), q(3, 0), q(1, 0)],
                false,
                "+159b9b48f68a3a5708373fa049b9372bd709b61b67a206a88b3",
            ),
            (
                [q(1, -20), q(1, -1), q(1, 0), q(63, -6)],
                true,
                "+30da69b5137ed545386f7fc461a7fc01dbad005e00f118bdc3f",
            ),
            (
                [q(1, -5), q(7, -3), q(1, 0), q(7, -1)],
                true,
                "+c7637d3b07934cb2340eb249d00b00aa63edfa3ac629483b14",
            ),
            (
                [q(0, 0), q(3, -3), q(1, 0), q(1, -4)],
                true,
                "+171dda87ba039c58a1ec14e1f7ee4a860a563b1e3ae39afacc4a",
            ),
        ];
        fn check<const W: usize>(a: &[Ball<16>; 4], j: bool, want: &Ball<16>, min_bits: f64) {
            let n = |b: &Ball<16>| b.widen::<W>();
            let got = if j {
                rj(&n(&a[0]), &n(&a[1]), &n(&a[2]), &n(&a[3]))
            } else {
                rf(&n(&a[0]), &n(&a[1]), &n(&a[2]))
            };
            let d = got.widen::<16>().sub_b(want);
            assert!(
                d.mid_mag_up().to_f64_up() <= got.radius_f64() + 2f64.powi(-200),
                "W={W} j={j} misses by {} (radius {})",
                d.mid_f64(),
                got.radius_f64()
            );
            assert!(
                got.rel_bits() > min_bits,
                "W={W} j={j} bits {}",
                got.rel_bits()
            );
        }
        for (a, j, h) in &cases {
            let want = parse(h);
            check::<4>(a, *j, &want, 110.0);
            check::<8>(a, *j, &want, 230.0);
            check::<16>(a, *j, &want, 470.0);
        }
    }

    #[test]
    fn carlson_and_sn_match_reference_values() {
        // References from mpmath at 50 digits (elliprf, elliprj, ellipk, ellipe, ellipfun).
        let rf_ref = 0.911_121_326_900_103_6; // R_F(0.3, 1.7, 2.2)
        let rj_ref = 0.930_687_365_729_324; // R_J(0.3, 1.7, 2.2, 0.9)
        let x = B::from_f64(0.3);
        let y = B::from_f64(1.7);
        let z = B::from_f64(2.2);
        let p = B::from_f64(0.9);
        let a = rf(&x, &y, &z);
        let b = rj(&x, &y, &z, &p);
        assert!((a.mid_f64() - rf_ref).abs() < 1e-15, "{}", a.mid_f64());
        assert!((b.mid_f64() - rj_ref).abs() < 1e-15, "{}", b.mid_f64());
        assert!(
            a.rel_bits() > 230.0 && b.rel_bits() > 220.0,
            "{} {}",
            a.rel_bits(),
            b.rel_bits()
        );
        let af = rf(&0.3f64, &1.7, &2.2);
        let bf = rj(&0.3f64, &1.7, &2.2, &0.9);
        assert!((af - rf_ref).abs() < 4e-16 && (bf - rj_ref).abs() < 4e-16);

        let e = Ell::new(&B::from_f64(0.37));
        assert!(
            (e.k.mid_f64() - 1.757_268_504_882_456).abs() < 1e-15,
            "{}",
            e.k.mid_f64()
        );
        assert!((e.ec.mid_f64() - 1.413_450_127_216_946_2).abs() < 1e-15);
        let s = e.sn(&B::from_f64(0.8));
        assert!(
            (s.mid_f64() - 0.697_854_808_613_573_5).abs() < 1e-15,
            "{}",
            s.mid_f64()
        );
        assert!(s.rel_bits() > 200.0, "{}", s.rel_bits());
        let ef = Ell::new(&0.37f64);
        assert!((ef.sn(&0.8) - 0.697_854_808_613_573_5).abs() < 1e-15);
    }
}
