//! Quadrature rules, all counting integrand evaluations.
use crate::real::Dd;
use grkit_metric::real::Real;

/// Gauss-Legendre nodes and weights on [0, 1] in f64 (from 200-bit values) and the same in rug.
pub fn legendre(n: usize) -> Vec<(rug::Float, rug::Float)> {
    let p = 220;
    let m = |x: f64| rug::Float::with_val(p, x);
    (0..n)
        .map(|i| {
            let mut x = m((std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos());
            let mut dp = m(0.0);
            for _ in 0..9 {
                let (mut p0, mut p1) = (m(1.0), x.clone());
                for k in 2..=n {
                    let t: rug::Float = (rug::Float::with_val(p, &x * &p1) * (2 * k - 1) as u32
                        - rug::Float::with_val(p, &p0 * (k - 1) as u32))
                        / k as u32;
                    p0 = p1;
                    p1 = t;
                }
                if n == 1 {
                    p0 = m(1.0);
                }
                let x2 = rug::Float::with_val(p, &x * &x) - 1u32;
                dp = (rug::Float::with_val(p, &x * &p1) - &p0) * n as u32 / x2;
                x -= rug::Float::with_val(p, &p1 / &dp);
            }
            let x2: rug::Float = 1u32 - rug::Float::with_val(p, &x * &x);
            let w: rug::Float = 1u32 / (x2 * rug::Float::with_val(p, &dp * &dp));
            ((x + 1u32) / 2u32, w)
        })
        .collect()
}

#[derive(Clone)]
pub struct Rule {
    pub name: &'static str,
    x: Vec<f64>,
    wk: Vec<f64>,
    wg: Vec<f64>,
}
const X21: [f64; 11] = [
    0.995657163025808080735527280689003,
    0.973906528517171720077964012084452,
    0.930157491355708226001207180059508,
    0.865063366688984510732096688423493,
    0.780817726586416897063717578345042,
    0.679409568299024406234327365114874,
    0.562757134668604683339000099272694,
    0.433395394129247190799265943165784,
    0.294392862701460198131126603103866,
    0.148874338981631210884826001129720,
    0.0,
];
const K21: [f64; 11] = [
    0.011694638867371874278064396062192,
    0.032558162307964727478818972459390,
    0.054755896574351996031381300244580,
    0.075039674810919952767043140916190,
    0.093125454583697605535065465083366,
    0.109387158802297641899210590325805,
    0.123491976262065851077958109831074,
    0.134709217311473325928054001771707,
    0.142775938577060080797094273138717,
    0.147739104901338491374841515972068,
    0.149445554002916905664936468389821,
];
const G21: [f64; 11] = [
    0.0,
    0.066671344308688137593568809893332,
    0.0,
    0.149451349150580593145776339657697,
    0.0,
    0.219086362515982043995534934228163,
    0.0,
    0.269266719309996355091226921569469,
    0.0,
    0.295524224714752870173892994651338,
    0.0,
];
const X15: [f64; 8] = [
    0.991455371120812639206854697526329,
    0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,
    0.741531185599394439863864773280788,
    0.586087235467691130294144845693013,
    0.405845151377397166906606412076961,
    0.207784955007898467600689403773245,
    0.0,
];
const K15: [f64; 8] = [
    0.022935322010529224963732008058970,
    0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,
    0.140653259715525918745189590510238,
    0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,
    0.204432940075298892414161999234649,
    0.209482141084727828012999174891714,
];
const G15: [f64; 8] = [
    0.0,
    0.129484966168869693270611432679082,
    0.0,
    0.279705391489276667901467771423780,
    0.0,
    0.381830050505118944950369775488975,
    0.0,
    0.417959183673469387755102040816327,
];
pub fn gk15() -> Rule {
    Rule {
        name: "Gauss-Kronrod 15",
        x: X15.into(),
        wk: K15.into(),
        wg: G15.into(),
    }
}
pub fn gk21() -> Rule {
    Rule {
        name: "Gauss-Kronrod 21",
        x: X21.into(),
        wk: K21.into(),
        wg: G21.into(),
    }
}

impl Rule {
    /// `(integral, |K − G|, QUADPACK's estimate)`.
    fn apply(
        &self,
        f: &mut impl FnMut(f64) -> f64,
        a: f64,
        b: f64,
        ev: &mut u64,
    ) -> (f64, f64, f64) {
        let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
        let n = self.x.len();
        let mut v = vec![(0.0, 0.0); n];
        let (mut k, mut g) = (0.0, 0.0);
        for j in 0..n {
            let (p, q) = if j == n - 1 {
                (f(c), 0.0)
            } else {
                let d = h * self.x[j];
                (f(c - d), f(c + d))
            };
            v[j] = (p, q);
            k += self.wk[j] * (p + q);
            g += self.wg[j] * (p + q);
        }
        *ev += 2 * n as u64 - 1;
        let mean = 0.5 * k;
        let asc: f64 = (0..n)
            .map(|j| {
                self.wk[j]
                    * ((v[j].0 - mean).abs()
                        + if j == n - 1 {
                            0.0
                        } else {
                            (v[j].1 - mean).abs()
                        })
            })
            .sum::<f64>()
            * h.abs();
        let e = ((k - g) * h).abs();
        let q = if asc > 0.0 && e > 0.0 {
            asc * (200.0 * e / asc).powf(1.5).min(1.0)
        } else {
            e
        };
        (k * h, e, q)
    }
    /// Largest error first, as `grkit_num::integrate`; `quadpack` picks the scaled estimate.
    pub fn adaptive(
        &self,
        mut f: impl FnMut(f64) -> f64,
        a: f64,
        b: f64,
        rel: f64,
        quadpack: bool,
    ) -> (f64, u64) {
        let mut ev = 0;
        let mut go = |a: f64, b: f64, ev: &mut u64| {
            let (v, e, q) = self.apply(&mut f, a, b, ev);
            (a, b, v, if quadpack { q } else { e })
        };
        let mut l = vec![go(a, b, &mut ev)];
        loop {
            let tot: f64 = l.iter().map(|x| x.2).sum();
            let err: f64 = l.iter().map(|x| x.3).sum();
            if err <= rel * tot.abs() || l.len() >= 399 {
                return (tot, ev);
            }
            let w = (0..l.len())
                .max_by(|&i, &j| l[i].3.total_cmp(&l[j].3))
                .unwrap();
            let (a, b, ..) = l[w];
            let m = 0.5 * (a + b);
            if !(m > a && m < b) {
                return (tot, ev);
            }
            l[w] = go(a, m, &mut ev);
            let r = go(m, b, &mut ev);
            l.push(r);
        }
    }
}

/// Tanh-sinh on `[a, b]`, halving the step until two levels agree; `f(x)` with `x` rebuilt from the nearer end.
pub fn tanh_sinh(mut f: impl FnMut(f64) -> f64, a: f64, b: f64, rel: f64) -> (f64, u64) {
    let mut ev = 0;
    let len = b - a;
    let mut term = |t: f64, ev: &mut u64| -> f64 {
        let s = std::f64::consts::FRAC_PI_2 * t.sinh();
        let q = (-2.0 * s.abs()).exp(); // 1 − tanh|s| = 2q/(1+q)
        let d = len * q / (1.0 + q);
        if d < 1e-300 {
            return 0.0;
        }
        let x = if s < 0.0 { a + d } else { b - d };
        *ev += 1;
        let w = std::f64::consts::FRAC_PI_2 * t.cosh() * 4.0 * q / ((1.0 + q) * (1.0 + q));
        let v = f(x);
        if v.is_finite() {
            0.5 * len * v * w
        } else {
            0.0
        }
    };
    let tmax = 3.2;
    let mut h = 0.5;
    let mut s = term(0.0, &mut ev);
    let mut k = 1;
    while k as f64 * h <= tmax {
        s += term(k as f64 * h, &mut ev) + term(-(k as f64) * h, &mut ev);
        k += 1;
    }
    let mut old = s * h;
    for _ in 0..9 {
        h *= 0.5;
        let mut k = 1;
        while k as f64 * h <= tmax {
            s += term(k as f64 * h, &mut ev) + term(-(k as f64) * h, &mut ev);
            k += 2;
        }
        let new = s * h;
        // the error roughly squares at each halving
        let d = (new - old).abs();
        if d * d <= rel * new.abs() * new.abs() * 1e-1 || d <= rel * new.abs() {
            return (new, ev);
        }
        old = new;
    }
    (old, ev)
}

pub struct Gl(pub Vec<(f64, f64)>);
impl Gl {
    pub fn new(n: usize) -> Self {
        Gl(legendre(n)
            .into_iter()
            .map(|(x, w)| (x.to_f64(), w.to_f64()))
            .collect())
    }
    pub fn run(&self, mut f: impl FnMut(f64) -> f64, a: f64, b: f64) -> (f64, u64) {
        let mut s = 0.0;
        for (x, w) in &self.0 {
            s += w * f(a + (b - a) * x);
        }
        (s * (b - a), self.0.len() as u64)
    }
}
/// A composite rule in double-double, for references.
pub fn dd_gl(f: impl Fn(Dd) -> Dd, a: Dd, b: Dd, panels: usize) -> Dd {
    let g: Vec<(Dd, Dd)> = legendre(40)
        .iter()
        .map(|(x, w)| (Dd::from_mp(x), Dd::from_mp(w)))
        .collect();
    let h = (b - a) / Dd::cst(panels as f64);
    let mut s = Dd::cst(0.0);
    for i in 0..panels {
        let lo = a + h * Dd::cst(i as f64);
        for (x, w) in &g {
            s = s + *w * f(lo + h * *x);
        }
    }
    s * h
}
