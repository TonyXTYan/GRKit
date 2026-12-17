//! The two benchmark problems, written once over [`Scalar`] so every number type runs the same arithmetic.
//!
//! 1. **Schwarzschild arrival** (the decision). In geometric units with `M = 1`, light sent radially outward
//!    from Schwarzschild radius `r1` reaches `r2 > r1` after coordinate time
//!    `Δt = (r2 − r1) + 2 ln((r2 − 2)/(r1 − 2))` (Schwarzschild 1916; e.g. Misner, Thorne and Wheeler 1973,
//!    §25.5). With a clock tick of `2^tick_log2` (in units of `M`), "has it arrived by tick n?" is
//!    `Δt · 2^(−tick_log2) ≤ n`. This is the GR version of SRKit's integer arrival predicate.
//! 2. **Kerr geodesic** (the long integration). A bound, inclined timelike orbit (`μ = 1`) in Boyer–Lindquist
//!    coordinates, in Mino time `λ` (Mino 2003), where the radial and polar motions decouple:
//!    `(dr/dλ)² = R(r)`, `(dz/dλ)² = Z(z)` with `z = cos θ`,
//!    `R = [E(r² + a²) − aL]² − Δ[r² + (L − aE)² + Q]`, `Δ = r² − 2r + a²`,
//!    `Z = Q − z²[Q + L² + a²(1 − E²)] + a²(1 − E²) z⁴`,
//!    `dt/dλ = (r² + a²)P/Δ − a²E(1 − z²) + aL`, `dφ/dλ = aP/Δ − aE + L/(1 − z²)`, `P = E(r² + a²) − aL`
//!    (Carter 1968; Fujita and Hikida 2009, eqs. 2–5). We integrate the second-order forms
//!    `r'' = R'(r)/2`, `z'' = Z'(z)/2` (no square roots, smooth through turning points) with classical RK4 at a
//!    fixed step, so only `+ − × ÷` are used and every type runs exactly the same sequence of operations.
//!    `pr² − R(r)` and `pz² − Z(z)` are first integrals and measure drift.

use crate::Scalar;

/// One arrival question: `r1 = m1·2^e1`, `r2 = m2·2^e2` (in `M`), tick `2^tick_log2`, deadline tick `n`.
#[derive(Clone, Copy, Debug)]
pub struct Arrival {
    pub r1: (i128, i32),
    pub r2: (i128, i32),
    pub tick_log2: i32,
    pub n: i64,
}

/// `Δt / tick` for radial light from `r1` to `r2` around a Schwarzschild hole of mass 1.
pub fn arrival_ticks<S: Scalar>(c: &Arrival) -> S {
    let r1 = S::from_dyadic(c.r1.0, c.r1.1);
    let r2 = S::from_dyadic(c.r2.0, c.r2.1);
    let two = S::from_f64(2.0);
    let ln = r2.sub(&two).div(&r1.sub(&two)).ln();
    let dt = r2.sub(&r1).add(&two.mul(&ln));
    dt.mul(&S::from_dyadic(1, -c.tick_log2))
}

/// Has the light arrived by tick `n`? (`None`: the type could not prove it either way.)
pub fn arrived<S: Scalar>(c: &Arrival) -> Option<bool> {
    arrival_ticks::<S>(c).le_int(c.n)
}

/// Constants of a Kerr orbit (all exact `f64` values, so every type starts from the same numbers).
#[derive(Clone, Copy, Debug)]
pub struct KerrOrbit {
    pub a: f64,
    pub e: f64,
    pub l: f64,
    pub q: f64,
    pub r0: f64,
}

/// The reference orbit: `a = 0.9`, pericentre 6, apocentre 10, `z_max = 0.5` (60° inclination), solved with
/// mpmath (`.ai/sessions/2026-12-17-claude-number-types-build/checks/kerr_orbit.py`) and rounded to `f64`.
/// Mino-time radial period 2.72175951919209.
pub const ORBIT: KerrOrbit = KerrOrbit {
    a: 0.9,
    e: 0.941_643_746_036_655_5,
    l: 2.698_635_115_195_776_4,
    q: 2.450_488_507_071_459_5,
    r0: 6.0,
};

/// Mino-time radial period of [`ORBIT`] (from mpmath quadrature of `2∫dr/√R` with the rounded constants).
pub const ORBIT_RADIAL_PERIOD: f64 = 2.721_759_519_192_09;

/// State `[r, z, t, φ, pr, pz]`.
pub type KState<S> = [S; 6];

struct KerrC<S> {
    a: S,
    a2: S,
    e: S,
    l: S,
    q: S,
    one: S,
    two: S,
    four: S,
    half: S,
    lae2: S, // (L − aE)²
    zc: S,   // Q + L² + a²(1 − E²)
    zq: S,   // a²(1 − E²)
}

impl<S: Scalar> KerrC<S> {
    fn new(o: &KerrOrbit) -> Self {
        let a = S::from_f64(o.a);
        let e = S::from_f64(o.e);
        let l = S::from_f64(o.l);
        let q = S::from_f64(o.q);
        let one = S::from_f64(1.0);
        let a2 = a.mul(&a);
        let lae = l.sub(&a.mul(&e));
        let zq = a2.mul(&one.sub(&e.mul(&e)));
        let zc = q.add(&l.mul(&l)).add(&zq);
        KerrC {
            lae2: lae.mul(&lae),
            zc,
            zq,
            a,
            a2,
            e,
            l,
            q,
            one,
            two: S::from_f64(2.0),
            four: S::from_f64(4.0),
            half: S::from_f64(0.5),
        }
    }

    /// `R(r)` and `R'(r)`.
    fn rr(&self, r: &S) -> (S, S) {
        let r2 = r.mul(r);
        let ra = r2.add(&self.a2);
        let p = self.e.mul(&ra).sub(&self.a.mul(&self.l));
        let d = r2.sub(&self.two.mul(r)).add(&self.a2);
        let k = r2.add(&self.lae2).add(&self.q);
        let big_r = p.mul(&p).sub(&d.mul(&k));
        // R' = 4 E r P − (2r − 2) K − 2 r Δ
        let dr = self
            .four
            .mul(&self.e)
            .mul(r)
            .mul(&p)
            .sub(&self.two.mul(r).sub(&self.two).mul(&k))
            .sub(&self.two.mul(r).mul(&d));
        (big_r, dr)
    }

    /// `Z(z)` and `Z'(z)`.
    fn zz(&self, z: &S) -> (S, S) {
        let z2 = z.mul(z);
        let big_z = self
            .q
            .sub(&z2.mul(&self.zc))
            .add(&self.zq.mul(&z2).mul(&z2));
        let dz = self
            .four
            .mul(&self.zq)
            .mul(&z2)
            .mul(z)
            .sub(&self.two.mul(&self.zc).mul(z));
        (big_z, dz)
    }

    fn deriv(&self, y: &KState<S>) -> KState<S> {
        let [r, z, _, _, pr, pz] = y;
        let r2 = r.mul(r);
        let ra = r2.add(&self.a2);
        let p = self.e.mul(&ra).sub(&self.a.mul(&self.l));
        let d = r2.sub(&self.two.mul(r)).add(&self.a2);
        let s2 = self.one.sub(&z.mul(z));
        let pd = p.div(&d);
        let dt = ra
            .mul(&pd)
            .sub(&self.a2.mul(&self.e).mul(&s2))
            .add(&self.a.mul(&self.l));
        let dphi = self
            .a
            .mul(&pd)
            .sub(&self.a.mul(&self.e))
            .add(&self.l.div(&s2));
        let (_, rp) = self.rr(r);
        let (_, zp) = self.zz(z);
        [
            pr.clone(),
            pz.clone(),
            dt,
            dphi,
            self.half.mul(&rp),
            self.half.mul(&zp),
        ]
    }
}

/// Initial state at pericentre on the equator, moving up: `r = r0, z = 0, t = φ = 0, pr = 0, pz = √Q`.
/// `√Q` is taken in the type's own arithmetic.
pub fn kerr_initial<S: Scalar>(o: &KerrOrbit) -> KState<S> {
    let z = S::from_f64(0.0);
    [
        S::from_f64(o.r0),
        z.clone(),
        z.clone(),
        z.clone(),
        z,
        S::from_f64(o.q).sqrt(),
    ]
}

/// `steps` RK4 steps of size `2^h_log2` in Mino time.
pub fn kerr_rk4<S: Scalar>(o: &KerrOrbit, y: &mut KState<S>, h_log2: i32, steps: usize) {
    let c = KerrC::<S>::new(o);
    let h = S::from_dyadic(1, h_log2);
    let h2 = S::from_dyadic(1, h_log2 - 1);
    let h6 = h.div(&S::from_f64(6.0));
    let two = S::from_f64(2.0);
    let axpy = |y: &KState<S>, k: &KState<S>, s: &S| -> KState<S> {
        core::array::from_fn(|i| y[i].add(&k[i].mul(s)))
    };
    for _ in 0..steps {
        let k1 = c.deriv(y);
        let k2 = c.deriv(&axpy(y, &k1, &h2));
        let k3 = c.deriv(&axpy(y, &k2, &h2));
        let k4 = c.deriv(&axpy(y, &k3, &h));
        *y = core::array::from_fn(|i| {
            let s = k1[i]
                .add(&two.mul(&k2[i]))
                .add(&two.mul(&k3[i]))
                .add(&k4[i]);
            y[i].add(&h6.mul(&s))
        });
    }
}

/// The first integrals `pr² − R(r)` and `pz² − Z(z)` (both 0 on the exact orbit).
pub fn kerr_constraints<S: Scalar>(o: &KerrOrbit, y: &KState<S>) -> (S, S) {
    let c = KerrC::<S>::new(o);
    let (rr, _) = c.rr(&y[0]);
    let (zz, _) = c.zz(&y[1]);
    (y[4].mul(&y[4]).sub(&rr), y[5].mul(&y[5]).sub(&zz))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Ball, Dd};

    #[test]
    fn schwarzschild_light_time_matches_closed_form() {
        // r1 = 3, r2 = 10: Δt = 7 + 2 ln 8 = 11.158883083359671856...
        let c = Arrival {
            r1: (3, 0),
            r2: (10, 0),
            tick_log2: 0,
            n: 11,
        };
        let v: f64 = arrival_ticks(&c);
        assert!((v - 11.158_883_083_359_672).abs() < 1e-14);
        assert_eq!(arrived::<f64>(&c), Some(false));
        assert_eq!(arrived::<Ball<4>>(&c), Some(false));
        assert_eq!(arrived::<Ball<4>>(&Arrival { n: 12, ..c }), Some(true));
    }

    #[test]
    fn kerr_orbit_returns_to_pericentre_after_one_radial_period() {
        // Independent check of the equations of motion: the RK4 orbit must come back to r = 6 with pr = 0 after
        // the radial period found by quadrature, and keep r in [6, 10].
        let h_log2 = -12;
        let steps = (ORBIT_RADIAL_PERIOD * 4096.0).round() as usize;
        let mut y = kerr_initial::<f64>(&ORBIT);
        kerr_rk4(&ORBIT, &mut y, h_log2, steps);
        assert!((y[0] - 6.0).abs() < 1e-5, "r = {}", y[0]);
        let mut y = kerr_initial::<f64>(&ORBIT);
        kerr_rk4(&ORBIT, &mut y, h_log2, steps / 2);
        assert!((y[0] - 10.0).abs() < 1e-4, "r = {}", y[0]);
        let (cr, cz) = kerr_constraints(&ORBIT, &y);
        assert!(cr.abs() < 1e-9 && cz.abs() < 1e-9, "{cr} {cz}");
    }

    #[test]
    fn double_double_tracks_the_ball_reference_closely() {
        let mut d = kerr_initial::<Dd>(&ORBIT);
        let mut b = kerr_initial::<Ball<8>>(&ORBIT);
        kerr_rk4(&ORBIT, &mut d, -7, 200);
        kerr_rk4(&ORBIT, &mut b, -7, 200);
        // Compare exactly: hi + lo is held exactly by the 256-bit ball.
        let dv = Ball::<8>::from_f64(d[2].hi).add_b(&Ball::from_f64(d[2].lo));
        let err = dv.sub_b(&b[2]).mid_f64().abs();
        assert!(
            err < 1e-24 * b[2].to_f64().abs().max(1.0),
            "t error {err:e}"
        );
    }
}
