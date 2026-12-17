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
//! The differences between the arguments shrink by 4 each step. When they agree to the working precision the
//! remaining integral is enclosed without any series: `R_F` and `R_J` decrease in every argument and
//! `R_F(c, c, c) = c^(−1/2)`, `R_J(c, c, c, c) = c^(−3/2)`, so for arguments inside the interval `H`,
//! `R_F ∈ H^(−1/2)` and `R_J ∈ H^(−3/2)`, evaluated in ball arithmetic over `H` (the hull of the arguments).
//! This costs about `bits/2` steps (no high-order series, so it is slow but needs no truncation bound).
//!
//! `R_C(x, y) = x^(−1/2) g(t)`, `t = (y − x)/x`, with `g(t) = Σ (−t)^k/(2k+1)` for `|t| ≤ 1/64` (tail
//! `≤ 2|t|^(K+1)`), `atan(√t)/√t` for `t > 0` and `atanh(√−t)/√−t` for `−1 < t < 0` (DLMF 19.2.17–19).
//!
//! # Jacobi `sn` (DLMF 22.2.4)
//!
//! `sn(u | m) = (θ₃(0)/θ₂(0)) · θ₁(v)/θ₄(v)` with `v = πu/(2K)` and nome `q = exp(−πK'/K)`. The `q^(1/4)` factors
//! cancel, leaving `Σ(−1)^n q^(n(n+1)) sin((2n+1)v) / Σ q^(n(n+1))` times `θ₃(0)/θ₄(v)`. Each series is cut at
//! `N` terms with its tail bounded by `q^((N+1)(N+2))/(1 − q)` (the `θ₁`, `θ₂` sums) or `2q^((N+1)²)/(1 − q)`
//! (the `θ₃`, `θ₄` sums). Good for `q` well below 1 (moderate `m`); as `m → 1` the series slows (inferred, not
//! tested beyond `m ≈ 0.5`).

use crate::real::Real;

fn conv<S: Real>(v: &[&S]) -> bool {
    let mean = v.iter().map(|x| x.to_f64()).sum::<f64>() / v.len() as f64;
    let tol = mean.abs() * libm::scalbn(1.0, -(S::bits() as i32) - 4);
    for i in 0..v.len() {
        for j in i + 1..v.len() {
            let d = v[i].sub(v[j]).to_f64().abs();
            if d.is_nan() || d > tol {
                return false;
            }
        }
    }
    true
}

fn steps<S: Real>() -> u32 {
    S::bits() + 64
}

/// Carlson's `R_F(x, y, z)`, all arguments `≥ 0`, at most one zero.
pub fn rf<S: Real>(x: &S, y: &S, z: &S) -> S {
    let (mut x, mut y, mut z) = (x.clone(), y.clone(), z.clone());
    for _ in 0..steps::<S>() {
        if conv(&[&x, &y, &z]) {
            break;
        }
        let (sx, sy, sz) = (x.sqrt0(), y.sqrt0(), z.sqrt0());
        let lam = sx.mul(&sy).add(&sy.mul(&sz)).add(&sz.mul(&sx));
        x = x.add(&lam).mul2(-2);
        y = y.add(&lam).mul2(-2);
        z = z.add(&lam).mul2(-2);
    }
    let h = x.hull(&y).hull(&z);
    S::from_i128(1).div(&h.sqrt())
}

/// Carlson's `R_J(x, y, z, p)`, `x, y, z ≥ 0` (at most one zero), `p > 0`.
pub fn rj<S: Real>(x: &S, y: &S, z: &S, p: &S) -> S {
    let (mut x, mut y, mut z, mut p) = (x.clone(), y.clone(), z.clone(), p.clone());
    let mut sum = S::from_i128(0);
    let mut fac = S::from_i128(1);
    let three = S::from_i128(3);
    for _ in 0..steps::<S>() {
        if conv(&[&x, &y, &z, &p]) {
            break;
        }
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
    let h = x.hull(&y).hull(&z).hull(&p);
    sum.add(&fac.div(&h.mul(&h.sqrt())))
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

impl<S: Real> Ell<S> {
    pub fn new(m: &S) -> Self {
        let one = S::from_i128(1);
        let zero = S::from_i128(0);
        let m1 = one.sub(m);
        let k = rf(&zero, &m1, &one);
        let ec = k.sub(&m.div_u(3).mul(&rd(&zero, &m1, &one)));
        let m_zero = m.to_f64() == 0.0 && m.radius_f64() == 0.0;
        let q = if m_zero {
            zero.clone()
        } else {
            let kp = rf(&zero, m, &one);
            S::pi().mul(&kp).div(&k).neg().exp()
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
