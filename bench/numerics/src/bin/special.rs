//! Elliptic integrals and Jacobi functions: Carlson's duplication (what the kits use) against the arithmetic-geometric
//! mean, Landen steps and theta series; in f64 (accuracy, operation counts) and in GRKit's wide balls (its own code run
//! over a counting type).
use grkit_prec::real::Real as PReal;
use grkit_prec::{Ball, Fnv, Scalar};
use grkit_render::kerr::ell::{rf, Jac};
use numerics_bench::real::{ops, Cnt, Real};
use numerics_bench::util::Rng;
use std::cell::RefCell;
use std::fmt::Write as _;

type Mp = rug::Float;
const P: u32 = 320;
fn mp(x: f64) -> Mp {
    Mp::with_val(P, x)
}

// ---------------------------------------------------------------- references at 320 bits (AGM, rug's own)

fn mp_k(mc: &Mp) -> Mp {
    let g = mp(1.0).agm(&mc.clone().sqrt());
    mp(1.0) * Mp::with_val(P, rug::float::Constant::Pi) / 2u32 / g
}
fn mp_rf(x: &Mp, y: &Mp, z: &Mp) -> Mp {
    let (mut x, mut y, mut z) = (x.clone(), y.clone(), z.clone());
    for _ in 0..170 {
        let (a, b, c) = (x.clone().sqrt(), y.clone().sqrt(), z.clone().sqrt());
        let l: Mp = Mp::with_val(P, &a * &b) + Mp::with_val(P, &b * &c) + Mp::with_val(P, &c * &a);
        x = (x + &l) / 4u32;
        y = (y + &l) / 4u32;
        z = (z + &l) / 4u32;
    }
    let m: Mp = (x + y + z) / 3u32;
    1u32 / m.sqrt()
}
fn rel(v: f64, t: &Mp) -> f64 {
    (Mp::with_val(P, v - t) / t).to_f64().abs()
}

// ---------------------------------------------------------------- f64 candidates, written over the operation counter

fn pw(x: f64) -> Cnt {
    Cnt(x)
}
/// π / (2 AGM(1, √mc)).
fn k_agm(mc: Cnt) -> Cnt {
    let (mut a, mut b) = (pw(1.0), mc.sqrt());
    // stop when the next step would change nothing: a − b below √ε
    while (a.0 - b.0).abs() > 1e-8 * a.0 {
        let t = pw(0.5) * (a + b);
        b = (a * b).sqrt();
        a = t;
    }
    pw(std::f64::consts::PI) / (a + b)
}
fn lib1(f: fn(f64) -> f64, x: Cnt) -> Cnt {
    let _ = x.sin();
    Cnt(f(x.0))
} // counted as one library call
fn lib2(f: fn(f64, f64) -> f64, y: Cnt, x: Cnt) -> Cnt {
    let _ = x.sin();
    Cnt(f(y.0, x.0))
}
/// F(φ|m) for |φ| ≤ π/2 by Bulirsch's el1 (descending Landen on tan φ): square roots and one arctangent.
fn f_bulirsch(tan: Cnt, mc: Cnt) -> Cnt {
    if tan.0 == 0.0 {
        return tan;
    }
    let (mut x, mut kc) = (tan, mc.sqrt());
    let _ = &mut x;
    let mut y = (pw(1.0) / x) * pw(1.0);
    y = if y.0 < 0.0 { -y } else { y };
    let mut m = pw(1.0);
    let mut l = 0i32;
    loop {
        let e = m * kc;
        let g = m;
        m = kc + m;
        y = -(e / y) + y;
        if y.0 == 0.0 {
            y = Cnt((e.0).sqrt() * 1e-8);
        }
        if (g.0 - kc.0).abs() > 1e-8 * g.0 {
            kc = pw(2.0) * e.sqrt();
            l *= 2;
            if y.0 < 0.0 {
                l += 1;
            }
        } else {
            break;
        }
    }
    if y.0 < 0.0 {
        l += 1;
    }
    let e = (lib1(libm::atan, m / y) + pw(std::f64::consts::PI * l as f64)) / m;
    if tan.0 < 0.0 {
        -e
    } else {
        e
    }
}
/// (sn, cn, dn) by Bulirsch 1965: AGM steps, one sine and cosine, divisions back up.
fn jac_bulirsch(u: Cnt, mc: Cnt) -> (Cnt, Cnt, Cnt) {
    let mut em = [pw(0.0); 14];
    let mut en = [pw(0.0); 14];
    let (mut a, mut emc) = (pw(1.0), mc);
    let mut l = 0;
    let mut c = pw(0.0);
    for i in 0..13 {
        l = i;
        em[i] = a;
        emc = emc.sqrt();
        en[i] = emc;
        c = pw(0.5) * (a + emc);
        if (a.0 - emc.0).abs() <= 1e-8 * a.0 {
            break;
        }
        emc = emc * a;
        a = c;
    }
    let u = u * c;
    let (mut sn, mut cn) = (u.sin(), u.cos());
    let mut dn = pw(1.0);
    if sn.0 != 0.0 {
        let mut aa = cn / sn;
        c = c * aa;
        for i in (0..=l).rev() {
            let b = em[i];
            aa = aa * c;
            c = c * dn;
            dn = (en[i] + aa) / (b + aa);
            aa = c / b;
        }
        let a = pw(1.0) / (c * c + pw(1.0)).sqrt();
        sn = if sn.0 >= 0.0 { a } else { -a };
        cn = c * sn;
    }
    (sn, cn, dn)
}
/// Operations of the kit's R_F in f64, by replaying its loop on the counter.
fn rf_count(x: f64, y: f64, z: f64) -> u64 {
    ops();
    let (mut x, mut y, mut z) = (pw(x), pw(y), pw(z));
    let a0 = (x + y + z) / pw(3.0);
    let q = 380.0
        * (a0.0 - x.0)
            .abs()
            .max((a0.0 - y.0).abs())
            .max((a0.0 - z.0).abs());
    let mut a = a0;
    let mut f = 1.0;
    while q * f >= a.0 {
        let (sx, sy, sz) = (x.sqrt(), y.sqrt(), z.sqrt());
        let lam = sx * sy + sy * sz + sz * sx;
        x = pw(0.25) * (x + lam);
        y = pw(0.25) * (y + lam);
        z = pw(0.25) * (z + lam);
        a = pw(0.25) * (a + lam);
        f *= 0.25;
    }
    // the closing series: 4 divisions, about 20 additions and products, one square root
    let mut t = a;
    for _ in 0..4 {
        t = t / a;
    }
    for _ in 0..20 {
        t = t + a;
    }
    let _ = t.sqrt();
    ops()
}
/// Operations of the kit's Landen form: (asin + sin) a level, then a sine, a cosine and a square root.
fn jac_kit_count(m: f64, mc: f64) -> u64 {
    if m == 0.0 {
        return 40;
    }
    let (mut a, mut b) = (1.0f64, mc.sqrt());
    let mut c = m.sqrt();
    let mut n = 0;
    while c.abs() > 1e-16 * a && n < 31 {
        let an = 0.5 * (a + b);
        c = 0.5 * (a - b);
        b = (a * b).sqrt();
        a = an;
        n += 1;
    }
    // the levels (√ and five cheap operations each) are kept in `Jac`, so only the call is counted
    n as u64 * (40 + 4 + 3) + 40 + 4 + 3
}

fn f64_part() {
    let mut rng = Rng::new(11);
    let mut out =
        String::from("function,range of m,method,mean ops,worst rel error (ulp of 2^-53),median\n");
    let u = 2f64.powi(-53);
    let ranges: [(&str, fn(&mut Rng) -> (f64, f64)); 3] = [
        ("0.01 to 0.99", |r| {
            let m = r.r(0.01, 0.99);
            (m, 1.0 - m)
        }),
        ("1-m from 1e-15 to 1e-2", |r| {
            let mc = r.lg(-15.0, -2.0);
            (1.0 - mc, mc)
        }),
        ("m from 1e-15 to 1e-2", |r| {
            let m = r.lg(-15.0, -2.0);
            (m, 1.0 - m)
        }),
    ];
    for (name, draw) in ranges {
        let mut acc: Vec<(&str, &str, Vec<f64>, u64)> = vec![
            ("K", "Carlson R_F (the kit)", vec![], 0),
            ("K", "AGM", vec![], 0),
            ("F", "Carlson R_F (the kit)", vec![], 0),
            ("F", "Bulirsch el1 (Landen on tan)", vec![], 0),
            ("sn cn dn", "Landen with asin (the kit)", vec![], 0),
            (
                "sn cn dn",
                "Bulirsch (Landen without library calls)",
                vec![],
                0,
            ),
        ];
        for _ in 0..4000 {
            let (m, mc) = draw(&mut rng);
            let mcm = mp(mc); // the complement is the exact input
            let mm: Mp = 1u32 - mcm.clone();
            let tk = mp_k(&mcm);
            acc[0].2.push(rel(rf(0.0, mc, 1.0), &tk));
            acc[0].3 += rf_count(0.0, mc, 1.0);
            ops();
            let v = k_agm(Cnt(mc));
            acc[1].3 += ops();
            acc[1].2.push(rel(v.0, &tk));
            // incomplete, from tan φ given exactly
            let tan = rng.lg(-3.0, 3.0);
            let t2 = Mp::with_val(P, mp(tan) * mp(tan));
            let c2: Mp = 1u32 / (1u32 + t2.clone());
            let s: Mp = mp(tan) * c2.clone().sqrt();
            let s2: Mp = Mp::with_val(P, &t2 * &c2);
            let d2: Mp = c2.clone() + Mp::with_val(P, &mcm * &s2);
            let tf = s.clone() * mp_rf(&c2, &d2, &mp(1.0));
            let (cf, sf) = (1.0 / (1.0 + tan * tan), tan / (1.0 + tan * tan).sqrt());
            acc[2].2.push(rel(sf * rf(cf, cf + mc * sf * sf, 1.0), &tf));
            acc[2].3 += rf_count(cf, cf + mc * sf * sf, 1.0);
            ops();
            let v = f_bulirsch(Cnt(tan), Cnt(mc));
            acc[3].3 += ops();
            acc[3].2.push(rel(v.0, &tf));
            // Jacobi functions at u = F rounded, corrected to first order for the rounding
            let uf = tf.to_f64();
            let du: Mp = uf - tf.clone();
            let c: Mp = c2.clone().sqrt();
            let d: Mp = d2.clone().sqrt();
            let sn: Mp = s.clone() + Mp::with_val(P, &c * &d) * &du;
            let cn: Mp = c.clone() - Mp::with_val(P, &s * &d) * &du;
            let dn: Mp = d.clone() - mm.clone() * Mp::with_val(P, &s * &c) * &du;
            let w = |t: (f64, f64, f64)| rel(t.0, &sn).max(rel(t.1, &cn)).max(rel(t.2, &dn));
            acc[4].2.push(w(Jac::new(m, mc).sncndn(uf)));
            acc[4].3 += jac_kit_count(m, mc);
            ops();
            let v = jac_bulirsch(Cnt(uf), Cnt(mc));
            acc[5].3 += ops();
            acc[5].2.push(w((v.0 .0, v.1 .0, v.2 .0)));
        }
        for (f, me, mut e, n) in acc {
            let l = e.len();
            e.sort_by(f64::total_cmp);
            writeln!(
                out,
                "{f},{name},{me},{:.0},{:.1},{:.2}",
                n as f64 / l as f64,
                e[l - 1] / u,
                e[l / 2] / u
            )
            .unwrap();
        }
    }
    print!("{out}");
    std::fs::write("results/special_f64.csv", out).unwrap();
}

// ---------------------------------------------------------------- wide precision: GRKit's own code over a counting ball

thread_local! { static C: RefCell<[u64; 4]> = const { RefCell::new([0; 4]) }; }
fn t(i: usize) {
    C.with(|c| c.borrow_mut()[i] += 1);
}
/// Counts since the last call: products, divisions and roots, elementary functions, small (word-sized) operations.
fn take() -> [u64; 4] {
    C.with(|c| std::mem::take(&mut *c.borrow_mut()))
}

#[derive(Clone, Debug)]
struct CB<const W: usize>(Ball<W>);
impl<const W: usize> Scalar for CB<W> {
    fn name() -> String {
        "counting ball".into()
    }
    const CERTIFIED: bool = true;
    fn from_f64(x: f64) -> Self {
        CB(<Ball<W> as Scalar>::from_f64(x))
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        CB(<Ball<W> as Scalar>::from_dyadic(m, e))
    }
    fn add(&self, o: &Self) -> Self {
        t(3);
        CB(self.0.add(&o.0))
    }
    fn sub(&self, o: &Self) -> Self {
        t(3);
        CB(self.0.sub(&o.0))
    }
    fn mul(&self, o: &Self) -> Self {
        t(0);
        CB(self.0.mul(&o.0))
    }
    fn div(&self, o: &Self) -> Self {
        t(1);
        CB(self.0.div(&o.0))
    }
    fn neg(&self) -> Self {
        CB(self.0.neg())
    }
    fn sqrt(&self) -> Self {
        t(1);
        CB(self.0.sqrt())
    }
    fn ln(&self) -> Self {
        t(2);
        CB(self.0.ln())
    }
    fn to_f64(&self) -> f64 {
        self.0.to_f64()
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        self.0.le_int(n)
    }
    fn radius_f64(&self) -> f64 {
        self.0.radius_f64()
    }
    fn fingerprint(&self, h: &mut Fnv) {
        self.0.fingerprint(h)
    }
    fn to_ref(&self) -> Ball<16> {
        self.0.to_ref()
    }
}
impl<const W: usize> PReal for CB<W> {
    fn bits() -> u32 {
        <Ball<W> as PReal>::bits()
    }
    fn mul2(&self, k: i32) -> Self {
        CB(self.0.mul2(k))
    }
    fn div_u(&self, k: u64) -> Self {
        t(3);
        CB(self.0.div_u(k))
    }
    fn sin_cos(&self) -> (Self, Self) {
        t(2);
        let (a, b) = self.0.sin_cos();
        (CB(a), CB(b))
    }
    fn exp(&self) -> Self {
        t(2);
        CB(self.0.exp())
    }
    fn atan(&self) -> Self {
        t(2);
        CB(self.0.atan())
    }
    fn pi() -> Self {
        CB(<Ball<W> as PReal>::pi())
    }
    fn sqrt0(&self) -> Self {
        t(1);
        CB(self.0.sqrt0())
    }
    fn hull(&self, o: &Self) -> Self {
        CB(self.0.hull(&o.0))
    }
    fn mid(&self) -> Self {
        CB(self.0.mid())
    }
    fn abs_up(&self) -> Self {
        CB(self.0.abs_up())
    }
    fn inflate(&self, e: &Self) -> Self {
        CB(self.0.inflate(&e.0))
    }
    fn pos(&self) -> bool {
        self.0.pos()
    }
    fn round_i128(&self) -> Option<i128> {
        self.0.round_i128()
    }
}

/// K and E together by the AGM: `K = π/2a`, `E = K (1 − Σ 2^(n−1) c_n²)`. After the last level, with `t = c²/a`, the
/// common limit lies within `t` of `a`: `a − b = c²/(a + b) < t`. The next `c` is below `t/2` and each one after is
/// squared again, so what is left of the sum is below `2^(n−1) t²`. The enclosures are widened by `t` and by four times
/// that. (`c²` alone, as first written, is no bound where `a + b < 1`.)
fn ke_agm<S: PReal>(m: &S) -> (S, S) {
    let one = S::from_i128(1);
    let (mut a, mut b) = (one.clone(), one.sub(m).sqrt());
    let mut s = m.mul2(-1);
    let mut n = 0;
    loop {
        let c = a.sub(&b).mul2(-1);
        let cc = c.mul(&c);
        n += 1;
        assert!(n < 20, "the AGM did not settle");
        s = s.add(&cc.mul2(n - 1));
        let an = a.add(&b).mul2(-1);
        if libm::log2(c.abs_up().to_f64()) < -(S::bits() as f64) / 2.0 - 4.0 {
            let c2_over_a = cc.div(&an);
            a = an.inflate(&c2_over_a.abs_up());
            s = s.inflate(&c2_over_a.mul(&c2_over_a).mul2(n + 1).abs_up());
            break;
        }
        b = a.mul(&b).sqrt();
        a = an;
    }
    let k = S::pi().div(&a.mul2(1));
    let e = k.mul(&one.sub(&s));
    (k, e)
}

/// (sn, cn, dn) by Bulirsch's form of the descending Landen transformation, in balls (levels to half the working bits).
fn jac_wide<S: PReal>(u: &S, m: &S) -> S {
    let one = S::from_i128(1);
    let (mut a, mut emc) = (one.clone(), one.sub(m));
    let (mut em, mut en) = (vec![], vec![]);
    let mut c;
    loop {
        em.push(a.clone());
        emc = emc.sqrt();
        en.push(emc.clone());
        c = a.add(&emc).mul2(-1);
        let d = a.sub(&emc).abs_up().to_f64();
        assert!(em.len() < 20, "the Landen steps did not settle");
        if libm::log2(d) < -(S::bits() as f64) / 2.0 - 4.0 {
            break;
        }
        emc = emc.mul(&a);
        a = c.clone();
    }
    let (sn, cn) = u.mul(&c).sin_cos();
    let mut dn = one.clone();
    let mut aa = cn.div(&sn);
    c = c.mul(&aa);
    for i in (0..em.len()).rev() {
        aa = aa.mul(&c);
        c = c.mul(&dn);
        dn = en[i].add(&aa).div(&em[i].add(&aa));
        aa = c.div(&em[i]);
    }
    let r = one.div(&c.mul(&c).add(&one).sqrt());
    if sn.to_f64() >= 0.0 {
        r
    } else {
        r.neg()
    }
}

fn wide<const W: usize>(out: &mut String) {
    use grkit_prec::ell::{rf as rfw, Ell};
    let bits = <CB<W> as PReal>::bits();
    for m0 in [0.1, 0.5, 0.9, 0.999] {
        let m = <CB<W> as Scalar>::from_f64(m0);
        let one = <CB<W> as PReal>::from_i128(1);
        let zero = <CB<W> as PReal>::from_i128(0);
        let mut line = |what: &str, how: &str, v: &CB<W>, n: [u64; 4], secs: f64| {
            writeln!(
                out,
                "{bits},{m0},{what},{how},{},{},{},{},{:.1},{:.1}",
                n[0],
                n[1],
                n[2],
                n[3],
                -libm::log2(v.0.radius_f64().max(1e-300) / v.to_f64().abs()),
                secs * 1e6
            )
            .unwrap();
        };
        fn time<R>(mut f: impl FnMut() -> R) -> (R, [u64; 4], f64) {
            take();
            let r = f();
            let n = take();
            let t0 = std::time::Instant::now();
            let mut k = 0;
            while t0.elapsed().as_secs_f64() < 0.02 {
                std::hint::black_box(f());
                k += 1;
            }
            let s = t0.elapsed().as_secs_f64() / k as f64;
            take();
            (r, n, s)
        }
        let (a, n, s) = time(|| rfw(&zero, &one.sub(&m), &one));
        line("K", "Carlson with a long series (the kit)", &a, n, s);
        let (b, n, s) = time(|| ke_agm(&m));
        line("K and E", "AGM", &b.0, n, s);
        let (e, n, s) = time(|| {
            let k = rfw(&zero, &one.sub(&m), &one);
            let d = grkit_prec::ell::rd(&zero, &one.sub(&m), &one);
            let e = k.sub(&m.div_u(3).mul(&d));
            (k, e)
        });
        line("K and E", "Carlson R_F and R_D (the kit)", &e.0, n, s);
        // the two routes must overlap
        let ov = |x: &CB<W>, y: &CB<W>| {
            let d = x.0.sub(&y.0);
            assert!(
                !d.pos() && !d.negv(),
                "enclosures at {bits} bits, m = {m0} do not overlap"
            );
        };
        ov(&a, &b.0);
        ov(&e.1, &b.1);
        let (el, n, s) = time(|| Ell::new(&m));
        line(
            "set-up for sn",
            "Carlson then theta series (the kit)",
            &el.k,
            n,
            s,
        );
        let u = <CB<W> as Scalar>::from_f64(0.7);
        let (x, n, s) = time(|| el.sn(&u));
        line("one sn", "theta series (the kit)", &x, n, s);
        let (y, n, s) = time(|| jac_wide(&u, &m));
        line("one sn", "Landen (Bulirsch); set-up included", &y, n, s);
        ov(&x, &y);
        let c2 = one.sub(&x.mul(&x));
        let d2 = one.sub(&m.mul(&x.mul(&x)));
        let (z, n, s) = time(|| x.mul(&rfw(&c2, &d2, &one)));
        line("F", "Carlson with a long series (the kit)", &z, n, s);
        ov(&z, &u);
    }
}

fn main() {
    f64_part();
    let mut out = String::from("bits,m,quantity,method,products,divisions and roots,elementary,small,bits kept,microseconds\n");
    wide::<4>(&mut out);
    wide::<8>(&mut out);
    wide::<16>(&mut out);
    wide::<32>(&mut out);
    print!(
        "{}",
        out.lines()
            .filter(|l| l.contains(",0.5,") || l.contains(",0.999,"))
            .collect::<Vec<_>>()
            .join("\n")
    );
    println!();
    std::fs::write("results/special_wide.csv", out).unwrap();
}
