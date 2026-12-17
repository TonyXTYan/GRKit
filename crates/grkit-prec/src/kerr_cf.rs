//! Bound Kerr geodesics in closed form (Fujita & Hikida 2009, Class. Quantum Grav. 26 135002), written over
//! [`Real`]: an `f64` evaluation for speed and a ball evaluation that is certified at any Mino time.
//!
//! Units `G = c = M = 1`, Boyer–Lindquist coordinates `(t, r, θ, φ)`, `z = cos θ`, Mino time `λ`
//! (`dλ = dτ/Σ`). Constants of motion per unit rest mass: energy `E < 1`, axial angular momentum `L`, Carter
//! constant `Q ≥ 0`.
//!
//! # Formulas (derived in `.ai/sessions/2026-12-17-claude-kerr-closed-form/checks/derive.py` and checked there
//! against a 40-digit ODE integration, agreement 1e-38)
//!
//! - Radial roots `r₁ > r₂ > r₃ > r₄` of `R(r) = (E²−1)r⁴ + 2r³ + (a²(E²−1) − L² − Q)r² + 2((L−aE)² + Q)r − a²Q`,
//!   the orbit between `r₂` (pericentre) and `r₁`.
//! - `r(λ) = r₃ + (r₂ − r₃)/(1 − h sn²(κλ | m_r))`, `h = (r₁−r₂)/(r₁−r₃)`,
//!   `m_r = (r₁−r₂)(r₃−r₄)/((r₁−r₃)(r₂−r₄))`, `κ = √((1−E²)(r₁−r₃)(r₂−r₄))/2`.
//! - `z(λ) = z₋ sn(√(β z₊²) λ | z₋²/z₊²)`, `β = a²(1−E²)`, `z±²` the roots of `βu² − (Q + L² + β)u + Q`.
//! - `dt/dλ = E r² + 2E r + 4E + A₊/(r−r₊) + A₋/(r−r₋) + a²E z²`, `A± = ±2r± P(r±)/(r₊−r₋)`;
//!   `dφ/dλ = B₊/(r−r₊) + B₋/(r−r₋) + L/(1−z²)`, `B± = ±a P(r±)/(r₊−r₋)`, `P = E(r²+a²) − aL` (partial
//!   fractions of the Mino-time equations; `r± = 1 ± √(1−a²)`).
//! - Their integrals in `u = κλ` reduce to `u`, `E(u)`, `Π(n; u)` and `∫du/(1 − n sn²)²`
//!   `= [nE(u) + (m−n)u + (2nm + 2n − n² − 3m)Π(n; u) − n² sn cn dn/(1 − n sn²)] / (2(m−n)(n−1))`.
//!
//! # Why it stays certified at any time
//!
//! Nothing is stepped. Each elliptic function of `u` is split as `u = 2Kj + u'` with `|u'| ≤ K`; the `j` whole
//! periods contribute `j ×` (a complete integral), and only `u'` is evaluated. The ball radius therefore grows
//! linearly with `λ` (from the radius of `κ`, `K` and the per-period integrals, about `2^−P` relative), not
//! exponentially as in step-by-step integration.
//!
//! The point `u'` is evaluated at an exact point `p` inside `[−K, K]`; a function whose derivative is bounded
//! by `L` is then within `L·|u' − p|` of its value at `p`, which is added to the radius. That bound uses the
//! supremum of each integrand over the orbit, computed by ball arithmetic over the whole radial range.
//!
//! The orbit starts at `λ = 0` at pericentre `r = r₂` on the equator, moving to `z > 0`, with `t = φ = 0`.

use crate::ell::{At, Ell};
use crate::problems::KerrOrbit;
use crate::real::Real;

/// The closed-form orbit, with every constant precomputed.
#[derive(Clone, Debug)]
pub struct KerrCf<S> {
    pub roots: [S; 4],
    e: S,
    kappa: S,
    h: S,
    rad: Ell<S>,
    np: S,
    nm: S,
    rp: S,
    rm: S,
    ap: S,
    am: S,
    bp: S,
    bm: S,
    per_t_r: S,
    per_phi_r: S,
    lip_t_r: S,
    lip_phi_r: S,
    zm: S,
    sz: S,
    um: S,
    pol: Ell<S>,
    cz: S,
    cphi: S,
    per_t_z: S,
    per_phi_z: S,
    lip_t_z: S,
    lip_phi_z: S,
}

/// The four roots of `c[0]x⁴ + … + c[4]` (Durand–Kerner in `f64`), real parts in descending order, or `None`
/// if any root is not real.
fn quartic_roots_f64(c: [f64; 5]) -> Option<[f64; 4]> {
    let b: Vec<f64> = c.iter().map(|x| x / c[0]).collect();
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let div = |a: (f64, f64), b: (f64, f64)| {
        let d = b.0 * b.0 + b.1 * b.1;
        ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
    };
    let scale = 1.0 + b.iter().skip(1).fold(0.0f64, |m, x| m.max(x.abs()));
    let mut z: Vec<(f64, f64)> = (0..4)
        .map(|i| {
            let ang = 0.4 + 1.5 * i as f64;
            (scale * libm::cos(ang), scale * libm::sin(ang))
        })
        .collect();
    for _ in 0..2000 {
        for i in 0..4 {
            let mut p = (1.0, 0.0);
            for &bk in &b[1..] {
                p = mul(p, z[i]);
                p.0 += bk;
            }
            let mut d = (1.0, 0.0);
            for j in 0..4 {
                if j != i {
                    d = mul(d, (z[i].0 - z[j].0, z[i].1 - z[j].1));
                }
            }
            let s = div(p, d);
            z[i] = (z[i].0 - s.0, z[i].1 - s.1);
        }
    }
    if z.iter().any(|w| w.1.abs() > 1e-6 * (1.0 + w.0.abs())) {
        return None;
    }
    let mut r: Vec<f64> = z.iter().map(|w| w.0).collect();
    r.sort_by(|x, y| y.partial_cmp(x).expect("finite roots"));
    Some([r[0], r[1], r[2], r[3]])
}

fn horner<S: Real>(c: &[S], x: &S) -> S {
    let mut acc = c[0].clone();
    for k in &c[1..] {
        acc = acc.mul(x).add(k);
    }
    acc
}

/// A root of the polynomial `c` near `x0`: Newton on exact midpoints, then (for a certified type) a proven sign
/// change across `[x − δ, x + δ]`, which by the intermediate value theorem contains a root.
fn root<S: Real>(c: &[S], dc: &[S], x0: f64) -> S {
    let mut x = S::from_f64(x0);
    let iters = 3 + (S::bits() as f64 / 40.0).log2().ceil().max(0.0) as usize;
    for _ in 0..iters {
        x = x.sub(&horner(c, &x).div(&horner(dc, &x))).mid();
    }
    if !S::CERTIFIED {
        return x;
    }
    for widen in [20, 40, 80] {
        let d = x.abs_up().mul2(widen - S::bits() as i32);
        let lo = x.sub(&d);
        let hi = x.add(&d);
        let (fl, fh) = (horner(c, &lo), horner(c, &hi));
        if (fl.pos() && fh.negv()) || (fl.negv() && fh.pos()) {
            return lo.hull(&hi);
        }
    }
    S::from_f64(f64::NAN)
}

impl<S: Real> KerrCf<S> {
    /// The orbit with the constants of `o` (taken as exact binary numbers). `o.r0` is not used: the orbit
    /// starts at its true pericentre `r₂`.
    pub fn new(o: &KerrOrbit) -> Self {
        let f = S::from_f64;
        let (a, e, l, q) = (f(o.a), f(o.e), f(o.l), f(o.q));
        let one = S::from_i128(1);
        let two = S::from_i128(2);
        let a2 = a.mul(&a);
        let e2m1 = e.mul(&e).sub(&one);
        let lae = l.sub(&a.mul(&e));
        let c = [
            e2m1.clone(),
            two.clone(),
            a2.mul(&e2m1).sub(&l.mul(&l)).sub(&q),
            two.mul(&lae.mul(&lae).add(&q)),
            a2.mul(&q).neg(),
        ];
        let dc = [c[0].mul2(2), S::from_i128(6), c[2].mul2(1), c[3].clone()];
        let cf: Vec<f64> = c.iter().map(|x| x.to_f64()).collect();
        let approx =
            quartic_roots_f64([cf[0], cf[1], cf[2], cf[3], cf[4]]).unwrap_or([f64::NAN; 4]);
        let roots = approx.map(|x0| root(&c, &dc, x0));
        let [r1, r2, r3, r4] = roots.clone();

        let ome2 = e2m1.neg();
        let kappa = ome2.mul(&r1.sub(&r3)).mul(&r2.sub(&r4)).sqrt().mul2(-1);
        let mr = r1
            .sub(&r2)
            .mul(&r3.sub(&r4))
            .div(&r1.sub(&r3).mul(&r2.sub(&r4)));
        let h = r1.sub(&r2).div(&r1.sub(&r3));
        let rad = Ell::new(&mr);

        let sq = one.sub(&a2).sqrt0();
        let rp = one.add(&sq);
        let rm = one.sub(&sq);
        let pf = |r: &S| e.mul(&r.mul(r).add(&a2)).sub(&a.mul(&l));
        let dr = rp.sub(&rm);
        let ap = rp.mul2(1).mul(&pf(&rp)).div(&dr);
        let am = rm.mul2(1).mul(&pf(&rm)).div(&dr).neg();
        let bp = a.mul(&pf(&rp)).div(&dr);
        let bm = a.mul(&pf(&rm)).div(&dr).neg();
        let nh = |hz: &S| r3.sub(hz).mul(&h).div(&r2.sub(hz));
        let np = nh(&rp);
        let nm = nh(&rm);

        let mut cf_ = KerrCf {
            roots,
            e: e.clone(),
            kappa,
            h,
            rad,
            np,
            nm,
            rp,
            rm,
            ap,
            am,
            bp,
            bm,
            per_t_r: one.clone(),
            per_phi_r: one.clone(),
            lip_t_r: one.clone(),
            lip_phi_r: one.clone(),
            zm: one.clone(),
            sz: one.clone(),
            um: one.clone(),
            pol: Ell::new(&S::from_i128(0)),
            cz: one.clone(),
            cphi: one.clone(),
            per_t_z: one.clone(),
            per_phi_z: one.clone(),
            lip_t_z: one.clone(),
            lip_phi_z: one.clone(),
        };

        // Whole radial periods (u = 2K): Π → 2Π(n|m), E → 2E(m), sn cn dn → 0.
        let r = &cf_.rad;
        let two_k = r.k.mul2(1);
        let per = cf_.brackets(
            &two_k,
            &r.pi_c(&cf_.h).mul2(1),
            &r.ec.mul2(1),
            &S::from_i128(0),
            &r.pi_c(&cf_.np).mul2(1),
            &r.pi_c(&cf_.nm).mul2(1),
        );
        cf_.per_t_r = per.0;
        cf_.per_phi_r = per.1;
        // Lipschitz bounds: the integrands over the whole radial range [r₂, r₁].
        let rr = r2.hull(&r1);
        let pole = |c: &S, hz: &S| c.div(&rr.sub(hz));
        let g_phi = pole(&cf_.bp, &cf_.rp).add(&pole(&cf_.bm, &cf_.rm));
        let g_t = e
            .mul(&rr.mul(&rr).add(&rr.mul2(1)).add(&S::from_i128(4)))
            .add(&pole(&cf_.ap, &cf_.rp))
            .add(&pole(&cf_.am, &cf_.rm));
        cf_.lip_t_r = g_t.abs_up();
        cf_.lip_phi_r = g_phi.abs_up();

        // Polar motion.
        let beta = a2.mul(&ome2);
        let cc = q.add(&l.mul(&l)).add(&beta);
        let a_zero = o.a == 0.0;
        let (um, up, sz, mz) = if a_zero {
            let um = q.div(&cc);
            (um, S::from_i128(0), cc.sqrt(), S::from_i128(0))
        } else {
            let disc = cc.mul(&cc).sub(&q.mul(&beta).mul2(2)).sqrt();
            let um = q.mul2(1).div(&cc.add(&disc));
            let up = cc.div(&beta).sub(&um);
            let sz = beta.mul(&up).sqrt();
            let mz = um.div(&up);
            (um, up, sz, mz)
        };
        cf_.pol = Ell::new(&mz);
        cf_.zm = um.sqrt0();
        // t_z(u) = c_z (u − E(u)), c_z = a²E u₊/s_z (from a²E ∫z² dλ, ∫sn² = (u − E)/m, u₋/m = u₊).
        cf_.cz = if a_zero {
            S::from_i128(0)
        } else {
            a2.mul(&e).mul(&up).div(&sz)
        };
        cf_.cphi = l.div(&sz);
        let p = &cf_.pol;
        cf_.per_t_z = cf_.cz.mul(&p.k.sub(&p.ec)).mul2(1);
        cf_.per_phi_z = cf_.cphi.mul(&p.pi_c(&um)).mul2(1);
        // d/du (u − E) = m sn² ≤ m; d/du Π(u₋; u) = 1/(1 − u₋ sn²) ≤ 1/(1 − u₋).
        cf_.lip_t_z = cf_.cz.mul(&mz).abs_up();
        cf_.lip_phi_z = cf_.cphi.div(&one.sub(&um)).abs_up();
        cf_.um = um;
        cf_.sz = sz;
        cf_
    }

    /// The radial brackets `(G_t, G_φ)` such that `t_r = G_t/κ`, `φ_r = G_φ/κ`, from `u`, `Π(h)`, `E`,
    /// `f = sn cn dn/(1 − h sn²)`, `Π(n₊)`, `Π(n₋)`.
    fn brackets(&self, u: &S, pi_h: &S, ee: &S, f: &S, pi_p: &S, pi_m: &S) -> (S, S) {
        let [_, r2, r3, _] = &self.roots;
        let one = S::from_i128(1);
        let m = &self.rad.m;
        let n = &self.h;
        let d23 = r2.sub(r3);
        let i1 = r3.mul(u).add(&d23.mul(pi_h));
        // ∫ du/(1 − n sn²)².
        let c3 = n
            .mul(m)
            .mul2(1)
            .add(&n.mul2(1))
            .sub(&n.mul(n))
            .sub(&m.mul(&S::from_i128(3)));
        let v2 = n
            .mul(ee)
            .add(&m.sub(n).mul(u))
            .add(&c3.mul(pi_h))
            .sub(&n.mul(n).mul(f))
            .div(&m.sub(n).mul(&n.sub(&one)).mul2(1));
        let i2 = r3
            .mul(r3)
            .mul(u)
            .add(&r3.mul(&d23).mul(pi_h).mul2(1))
            .add(&d23.mul(&d23).mul(&v2));
        let j = |hz: &S, nh: &S, pi_n: &S| {
            let ratio = n.div(nh);
            ratio
                .mul(u)
                .add(&one.sub(&ratio).mul(pi_n))
                .div(&r2.sub(hz))
        };
        let jp = j(&self.rp, &self.np, pi_p);
        let jm = j(&self.rm, &self.nm, pi_m);
        let gt = self
            .e
            .mul(&i2.add(&i1.mul2(1)).add(&u.mul2(2)))
            .add(&self.ap.mul(&jp))
            .add(&self.am.mul(&jm));
        let gp = self.bp.mul(&jp).add(&self.bm.mul(&jm));
        (gt, gp)
    }

    /// `[r, z, t, φ]` at Mino time `λ`.
    pub fn at(&self, lam: &S) -> [S; 4] {
        let one = S::from_i128(1);
        let [_, r2, r3, _] = &self.roots;
        // Radial.
        let ur = self.kappa.mul(lam);
        let (j, p, d) = self.rad.reduce(&ur);
        let a: At<S> = self.rad.at(&p);
        let st = a.s.inflate(&d); // sn is 1-Lipschitz
        let r = r3.add(&r2.sub(r3).div(&one.sub(&self.h.mul(&st.mul(&st)))));
        let ee = self.rad.e_inc(&a);
        let pi_h = self.rad.pi_inc(&a, &self.h);
        let pi_p = self.rad.pi_inc(&a, &self.np);
        let pi_m = self.rad.pi_inc(&a, &self.nm);
        let f =
            a.s.mul(&a.c2.sqrt0())
                .mul(&a.d2.sqrt0())
                .div(&one.sub(&self.h.mul(&a.s2)));
        let (gt, gp) = self.brackets(&p, &pi_h, &ee, &f, &pi_p, &pi_m);
        let jj = S::from_i128(j);
        let gt = jj
            .mul(&self.per_t_r)
            .add(&gt.inflate(&self.lip_t_r.mul(&d)));
        let gp = jj
            .mul(&self.per_phi_r)
            .add(&gp.inflate(&self.lip_phi_r.mul(&d)));
        let t_r = gt.div(&self.kappa);
        let phi_r = gp.div(&self.kappa);
        // Polar.
        let uz = self.sz.mul(lam);
        let (jz, pz, dz) = self.pol.reduce(&uz);
        let b = self.pol.at(&pz);
        // sn(u' + 2Kj) = (−1)^j sn(u'); the integrals depend on sn² only.
        let sz_ = if jz % 2 == 0 { b.s.clone() } else { b.s.neg() };
        let z = self.zm.mul(&sz_.inflate(&dz));
        let jz = S::from_i128(jz);
        let t_z = jz.mul(&self.per_t_z).add(
            &self
                .cz
                .mul(&pz.sub(&self.pol.e_inc(&b)))
                .inflate(&self.lip_t_z.mul(&dz)),
        );
        let phi_z = jz.mul(&self.per_phi_z).add(
            &self
                .cphi
                .mul(&self.pol.pi_inc(&b, &self.um))
                .inflate(&self.lip_phi_z.mul(&dz)),
        );
        [r, z, t_r.add(&t_z), phi_r.add(&phi_z)]
    }

    /// Mino-time radial period `Λ_r = 2K(m_r)/κ`.
    pub fn radial_period(&self) -> S {
        self.rad.k.mul2(1).div(&self.kappa)
    }

    /// Mino-time polar period `Λ_θ = 4K(m_z)/s_z`.
    pub fn polar_period(&self) -> S {
        self.pol.k.mul2(2).div(&self.sz)
    }

    /// Mean `dt/dλ` (Fujita–Hikida's `Γ`): the radial part over one radial period plus the polar part over one
    /// polar period. Times `Λ_r` it is the coordinate time per radial period.
    pub fn mean_dt_dlambda(&self) -> S {
        let gr = self.per_t_r.div(&self.kappa).div(&self.radial_period());
        // One polar period is u_z = 4K, i.e. two of the 2K blocks.
        let gz = self.per_t_z.mul2(1).div(&self.polar_period());
        gr.add(&gz)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problems::{ORBIT, ORBIT_RADIAL_PERIOD};
    use crate::{Ball, Scalar};

    #[test]
    fn f64_closed_form_matches_the_ball_and_the_known_period() {
        let cf = KerrCf::<f64>::new(&ORBIT);
        assert!((cf.radial_period() - ORBIT_RADIAL_PERIOD).abs() < 1e-13);
        let cb = KerrCf::<Ball<8>>::new(&ORBIT);
        for lam in [0.0, 0.7, 2.0, 4.1, 6.3, 1000.5] {
            let x = cf.at(&lam);
            let y = cb.at(&Ball::from_f64(lam));
            for i in 0..4 {
                let d = (x[i] - y[i].mid_f64()).abs();
                assert!(
                    d < 1e-11 * (1.0 + x[i].abs()),
                    "λ={lam} i={i} {} {}",
                    x[i],
                    y[i].mid_f64()
                );
                assert!(
                    y[i].rel_bits() > 150.0 || y[i].radius_f64() < 1e-40,
                    "bits {} {}",
                    i,
                    y[i].rel_bits()
                );
            }
        }
    }

    /// `|x| · 2^200` in hex, with a sign, as a 512-bit ball (exact).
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

    /// Every value of the independent 60-digit ODE oracle lies inside the 512-bit closed-form ball (allowing
    /// 2^−150 for the oracle's own error), and the 128-bit ball holds the 512-bit midpoint.
    #[test]
    fn balls_contain_the_independent_ode_oracle() {
        let cb = KerrCf::<Ball<16>>::new(&ORBIT);
        let c4 = KerrCf::<Ball<4>>::new(&ORBIT);
        let mut rows = 0;
        for line in include_str!("kerr_cf_oracle.txt").lines() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let mut it = line.split_whitespace();
            let lam: f64 = it.next().unwrap().parse().unwrap();
            let got = cb.at(&Ball::from_f64(lam));
            let got4 = c4.at(&Ball::from_f64(lam));
            for (i, tok) in it.enumerate() {
                let want = parse(tok);
                let diff = got[i].sub_b(&want);
                let slack = got[i].radius_f64() + 2f64.powi(-150);
                assert!(
                    diff.abs_up_mag().to_f64_up() <= slack,
                    "λ={lam} i={i} diff {} radius {}",
                    diff.mid_f64(),
                    got[i].radius_f64()
                );
                assert!(
                    got[i].radius_f64() < 1e-130,
                    "radius {}",
                    got[i].radius_f64()
                );
                let d4 = got4[i].widen::<16>().sub_b(&got[i].mid_ball());
                assert!(
                    d4.mid_mag_up().to_f64_up() <= got4[i].radius_f64(),
                    "128-bit ball misses: λ={lam} i={i}"
                );
            }
            rows += 1;
        }
        assert_eq!(rows, 5);
    }

    /// After 10^6 and 10^20 whole radial periods the orbit is back at pericentre: `r(nΛ_r)` contains `r₂`, with a
    /// radius that has grown only linearly with `n`.
    #[test]
    fn certified_after_huge_numbers_of_orbits() {
        let cb = KerrCf::<Ball<16>>::new(&ORBIT);
        let per = cb.radial_period();
        for n in [1_000_000i128, 100_000_000_000_000_000_000i128] {
            let lam = per.mul_b(&Ball::from_dyadic(n, 0));
            let [r, _, t, _] = cb.at(&lam);
            let d = r.sub_b(&cb.roots[1]);
            assert!(d.mid_mag_up().to_f64_up() <= d.radius_f64(), "n={n}");
            assert!(r.radius_f64() < 1e-100, "n={n} r radius {}", r.radius_f64());
            assert!(t.rel_bits() > 380.0, "n={n} t bits {}", t.rel_bits());
        }
    }

    /// The closed form agrees with the independent f64 RK4 integration (from r = 6, not the exact pericentre,
    /// and with RK4 truncation error) to its accuracy over three radial periods, z sign included.
    #[test]
    fn f64_closed_form_agrees_with_rk4() {
        let cf = KerrCf::<f64>::new(&ORBIT);
        let mut y = crate::problems::kerr_initial::<f64>(&ORBIT);
        let mut lam = 0.0;
        for _ in 0..8 {
            crate::problems::kerr_rk4(&ORBIT, &mut y, -7, 128);
            lam += 1.0;
            let x = cf.at(&lam);
            for i in 0..4 {
                assert!(
                    (x[i] - y[i]).abs() < 1e-7 * (1.0 + x[i].abs()),
                    "λ={lam} i={i} {} {}",
                    x[i],
                    y[i]
                );
            }
        }
    }
}
