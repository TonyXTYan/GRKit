//! Gas that holds itself together, against what has a closed form. Lengths in the radius of a cloud and G = M = 1 unless something else is said.

use grkit_methods::ball::{last, Ball, Star};
use grkit_methods::clouds::{waves, Edge, Gas, Meeting, Sums};

const PI: f64 = core::f64::consts::PI;
fn norm(x: [f64; 3]) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}
fn middle(n: usize) -> usize {
    (n / 2 * n + n / 2) * n + n / 2
}
fn energy(s: &Sums) -> f64 {
    s.moving + s.inner + s.bound
}
/// One cloud of gas of atoms on `n`³ cells from −1.6 to 1.6, at rest in itself, that goes along with `v`.
fn ball(n: usize, v: [f64; 3]) -> Gas {
    let it = Ball::new(5.0 / 3.0);
    let mut gas = Gas::new(n, 1.6, 5.0 / 3.0, [1e-7, 1e-11], |x| {
        let [rho, p] = it.at(1.0, 1.0, norm(x));
        [rho, v[0], v[1], v[2], p, 1.0]
    });
    gas.settle(12);
    gas
}

#[test]
fn lane_and_emdens_numbers() {
    // ξ₁ and the middle's density over the mean: n = 1 in closed form, the others from Chandrasekhar 1939, table 4
    for (n, end, dense) in [
        (1.0, PI, PI * PI / 3.0),
        (1.5, 3.65375, 5.99071),
        (2.0, 4.35287, 11.40254),
        (3.0, 6.89685, 54.1825),
    ] {
        let b = Ball::new(1.0 + 1.0 / n);
        assert!((b.end - end).abs() < 6e-6, "{n}: {}", b.end);
        assert!((b.dense() / dense - 1.0).abs() < 2e-6, "{n}: {}", b.dense());
    }
    // n = 1 is sin ξ/ξ all through, and its mass within ξ goes as sin ξ − ξ cos ξ
    let b = Ball::new(2.0);
    for r in [0.1, 0.35, 0.7, 0.95] {
        let x = PI * r;
        let [rho, p] = b.at(2.0, 3.0, 3.0 * r);
        let middle = 2.0 * PI / (4.0 * 27.0); // πm/4R³
        assert!((rho / (middle * x.sin() / x) - 1.0).abs() < 1e-6);
        // P = Kρ² with K = 2R²/π
        assert!((p / (18.0 / PI * rho * rho) - 1.0).abs() < 1e-6);
        assert!((b.within(r) - (x.sin() - x * x.cos()) / PI).abs() < 1e-6);
    }
    // m(r)/r is largest where tan ξ = ξ/(1 − ξ²), at ξ = 2.7437
    assert!((b.deepest() - (2.743707f64.sin() / 2.743707 - 2.743707f64.cos())).abs() < 1e-6);
}
#[test]
fn the_last_ball_that_is_stable() {
    // R/2m and the pressure over the density in the middle, from the same equations with the enthalpy in place of the radius as what goes on, by an integrator of eighth order to 1e-12 (oracle/cas/checks/clouds.py does it again)
    for (gamma, r, warm) in [
        (1.36, 41.456066, 0.01038687),
        (1.4, 16.430126, 0.02680684),
        (1.5, 6.734534, 0.07104464),
        (1.6, 4.447634, 0.11820535),
        (5.0 / 3.0, 3.716003, 0.15064215),
        (2.0, 2.331663, 0.31824222),
    ] {
        let s = last(gamma);
        assert!(
            (s.compact() * r - 1.0).abs() < 3e-3,
            "{gamma}: {}",
            1.0 / s.compact()
        );
        assert!((s.warm / warm - 1.0).abs() < 2e-3, "{gamma}: {}", s.warm);
    }
    // gas that is hardly relativistic: Newton's ball again, with 2m/R = 2(n + 1)·ξ₁|θ′₁|·P/ρ
    let b = Ball::new(5.0 / 3.0);
    let s = Star::new(5.0 / 3.0, 1e-5);
    assert!((s.compact() / (2.0 * 2.5 * b.end * b.slope * 1e-5) - 1.0).abs() < 1e-4);
    // Chandrasekhar 1964: near 4/3 it gives way at 2m/R = (Γ − 4/3)/1.1245
    let s = last(4.0 / 3.0 + 0.002);
    assert!(
        (s.compact() * 1.1245 / 0.002 - 1.0).abs() < 0.02,
        "{}",
        0.002 / s.compact()
    );
}
#[test]
fn outside_of_what_there_is() {
    for gamma in [0.0, 1.0, 1.1, 1.2, 1.2001, f64::NAN, f64::INFINITY] {
        let b = Ball::new(gamma);
        assert!(
            b.end.is_nan() && b.dense().is_nan() && b.at(1.0, 1.0, 0.5)[0].is_nan(),
            "{gamma}"
        );
    }
    assert!((Ball::new(1.25).end - 14.971546).abs() < 1e-3); // n = 4
    assert!(
        last(1.3).mass.is_nan()
            && last(f64::NAN).compact().is_nan()
            && Star::new(1.5, -1.0).mass.is_nan()
    );
}
#[test]
fn slow_clouds_pass_as_far_off_as_they_can() {
    let of = |near, fast| Meeting {
        m: [0.03, 0.01],
        r: [1.0, 0.5],
        gamma: 5.0 / 3.0,
        near,
        fast,
        apart: 1.3,
    };
    for (near, fast, comes) in [
        (1.2, 0.6, 1.3 * 0.36 / 0.64),
        (0.5, 0.6, 0.5),
        (1.2, 0.8, 1.2),
        (5.0, 1.0, 1.3),
    ] {
        let [(a, u), (b, v)] = of(near, fast).starts();
        let (d, w) = (b[0] - a[0], [v[0] - u[0], v[1] - u[1]]);
        // ½v² − M/d and d·v across give the nearest place of the orbit that points have
        let (e, h) = (0.5 * (w[0] * w[0] + w[1] * w[1]) - 0.04 / d, d * w[1]);
        let nearest = h * h / (0.04 + (0.04 * 0.04 + 2.0 * e * h * h).max(0.0).sqrt());
        assert!(
            (nearest / 1.5 - comes).abs() < 1e-9,
            "{near} {fast}: {}",
            nearest / 1.5
        );
    }
}
#[test]
fn a_cloud_keeps_still() {
    let mut off = vec![];
    for n in [32, 48] {
        let mut g = ball(n, [0.0; 3]);
        let (a, w) = (g.sums(), g.prim(middle(n))[0]);
        assert!(g.unsettled() < 1e-7);
        let mut most = 0.0_f64;
        for k in 1..=8 {
            g.go(0.5 * k as f64);
            most = most.max((g.prim(middle(n))[0] / w - 1.0).abs());
        }
        let b = g.sums();
        assert!(
            (b.mass + g.out - a.mass).abs() < 3e-6,
            "{}",
            b.mass + g.out - a.mass
        );
        assert!(
            (energy(&b) / energy(&a) - 1.0).abs() < 2e-3,
            "{}",
            energy(&b) / energy(&a)
        );
        assert!(
            norm(b.push) < 1e-9 && g.unsettled() < 1e-3,
            "{:?} {}",
            b.push,
            g.unsettled()
        );
        off.push(most);
    }
    // its middle swings a little, and with cells two thirds as wide about 9/4 times less
    assert!(
        off[0] < 0.1 && off[1] < 0.05 && off[0] / off[1] > 1.9,
        "{off:?}"
    );
}
#[test]
fn a_cloud_that_goes_along_stays_as_it_is() {
    let n = 48;
    let mut g = ball(n, [0.3, 0.1, 0.0]);
    let w = g.prim(middle(n))[0];
    g.go(1.2);
    let s = g.sums();
    assert!((s.push[0] / s.mass - 0.3).abs() < 3e-3 && (s.push[1] / s.mass - 0.1).abs() < 3e-3);
    let at: [f64; 3] = core::array::from_fn(|c| {
        (0..n * n * n)
            .map(|k| g.cells[k][0] * g.place(k)[c])
            .sum::<f64>()
            / (0..n * n * n).map(|k| g.cells[k][0]).sum::<f64>()
    });
    assert!(
        (at[0] - 0.36).abs() < 2e-3 && (at[1] - 0.12).abs() < 2e-3,
        "{at:?}"
    );
    let most = g.cells.iter().map(|u| u[0]).fold(0.0, f64::max);
    assert!((most / w - 1.0).abs() < 0.06, "{}", most / w);
}
#[test]
fn a_heavier_cloud_stays_in_balance() {
    // twice the gas all at once, and it is as wide as before
    let n = 32;
    let mut g = ball(n, [0.0; 3]);
    let (a, w) = (g.sums(), g.prim(middle(n)));
    g.weigh([2.0, 7.0]);
    g.settle(12);
    let b = g.sums();
    assert!(
        (b.mass / a.mass - 2.0).abs() < 1e-3
            && (b.bound / a.bound - 4.0).abs() < 1e-2
            && (b.inner / a.inner - 4.0).abs() < 1e-2
    );
    g.go(3.0 / 2_f64.sqrt());
    let v = g.prim(middle(n));
    assert!((v[0] / w[0] / 2.0 - 1.0).abs() < 0.1, "{}", v[0] / w[0]);
}
#[test]
fn gas_without_pressure_falls_in_on_time() {
    // an even ball: r = R cos²β at the time (β + ½ sin 2β)√(R³/2M)
    let n = 48;
    let mut g = Gas::new(n, 1.2, 5.0 / 3.0, [1e-6, 1e-12], |x| {
        [
            if norm(x) < 1.0 { 3.0 / (4.0 * PI) } else { 0.0 },
            0.0,
            0.0,
            0.0,
            1e-9,
            1.0,
        ]
    });
    g.settle(12);
    let wide = |g: &Gas| {
        let (a, b) = (0..n * n * n).fold((0.0, 0.0), |(a, b), k| {
            let (m, r) = (g.cells[k][0], norm(g.place(k)));
            (a + m, b + m * r * r)
        });
        (b / a).sqrt()
    };
    let (first, all) = (wide(&g), g.sums().mass);
    for (b, off) in [(0.3_f64, 6e-3), (0.5, 1.6e-2), (0.7, 4e-2)] {
        g.go((b + 0.5 * (2.0 * b).sin()) / (2.0 * all).sqrt());
        let r = wide(&g) / first;
        assert!(
            (r / b.cos().powi(2) - 1.0).abs() < off,
            "{b}: {r} {}",
            b.cos().powi(2)
        );
    }
}

/// Riemann's problem for gas at rest on both sides, in closed form but for one root: density, speed and pressure at `x/t`.
fn riemann([rl, pl]: [f64; 2], [rr, pr]: [f64; 2], g: f64, s: f64) -> [f64; 3] {
    let (cl, cr) = ((g * pl / rl).sqrt(), (g * pr / rr).sqrt());
    let wave = |p: f64, r: f64, q: f64, c: f64| {
        if p > q {
            (p - q) * (2.0 / ((g + 1.0) * r) / (p + (g - 1.0) / (g + 1.0) * q)).sqrt()
        } else {
            2.0 * c / (g - 1.0) * ((p / q).powf((g - 1.0) / (2.0 * g)) - 1.0)
        }
    };
    let (mut low, mut high) = (pr, pl);
    for _ in 0..80 {
        let p = 0.5 * (low + high);
        if wave(p, rl, pl, cl) + wave(p, rr, pr, cr) > 0.0 {
            high = p;
        } else {
            low = p;
        }
    }
    let p = low;
    let v = wave(p, rr, pr, cr);
    let after = rl * (p / pl).powf(1.0 / g);
    let tail = v - cl * (p / pl).powf((g - 1.0) / (2.0 * g));
    let b = (g - 1.0) / (g + 1.0);
    let front = cr * ((g + 1.0) / (2.0 * g) * p / pr + (g - 1.0) / (2.0 * g)).sqrt();
    if s < -cl {
        [rl, 0.0, pl]
    } else if s < tail {
        let c = (2.0 * cl - (g - 1.0) * s) / (g + 1.0);
        let k = (c / cl).powf(2.0 / (g - 1.0));
        [rl * k, 2.0 / (g + 1.0) * (cl + s), pl * k.powf(g)]
    } else if s < v {
        [after, v, p]
    } else if s < front {
        [rr * (p / pr + b) / (b * p / pr + 1.0), v, p]
    } else {
        [rr, 0.0, pr]
    }
}
#[test]
fn sods_tube() {
    // Sod 1978, along each axis in turn
    let mut off = vec![];
    for (n, axis) in [(32, 0), (64, 0), (32, 1), (32, 2)] {
        let mut g = Gas::new(n, 0.5, 1.4, [1e-9, 1e-12], |x| {
            if x[axis] < 0.0 {
                [1.0, 0.0, 0.0, 0.0, 1.0, 1.0]
            } else {
                [0.125, 0.0, 0.0, 0.0, 0.1, 0.0]
            }
        });
        g.edge = Edge::Same;
        g.pulls = false;
        g.go(0.2);
        let mut sum = 0.0;
        for k in 0..n * n * n {
            let w = riemann([1.0, 1.0], [0.125, 0.1], 1.4, g.place(k)[axis] / 0.2);
            sum += (g.cells[k][0] - w[0]).abs();
        }
        off.push(sum / (n * n * n) as f64);
    }
    assert!(off[1] < 0.011 && off[0] / off[1] > 1.6, "{off:?}");
    assert!((off[2] / off[0] - 1.0).abs() < 1e-9 && (off[3] / off[0] - 1.0).abs() < 1e-9);
}
#[test]
fn sedovs_blast() {
    // energy 1 in the middle of even gas of density 1: the shock is at 1.1517 (Et²/ρ)^(1/5) for Γ = 5/3 (Sedov 1959)
    let n = 48;
    let size = (1.0_f64 / 24.0).powi(3); // of a cell
    let mut g = Gas::new(n, 1.0, 5.0 / 3.0, [1e-9, 1e-14], |x| {
        let inner = if norm(x) < 1.8 / 24.0 { 1.0 } else { 0.0 };
        [1.0, 0.0, 0.0, 0.0, 1e-5 + inner, 1.0]
    });
    let warm: f64 = (0..n * n * n).map(|k| g.cells[k][4] * size).sum();
    g.edge = Edge::Same;
    g.pulls = false;
    let t = (0.7_f64 / 1.15167).powf(2.5) / warm.sqrt();
    g.go(t);
    let most = g.cells.iter().map(|u| u[0]).fold(0.0, f64::max);
    assert!(most > 2.0, "{most}"); // 4 behind the shock, on cells as fine as one likes
                                   // where the gas is that has been swept together
    let (mut sum, mut all) = (0.0, 0.0);
    for k in 0..n * n * n {
        let r = norm(g.place(k));
        let w = (g.cells[k][0] - 1.0).max(0.0);
        if r < 0.95 {
            sum += w * r;
            all += w;
        }
    }
    let peak = sum / all;
    assert!((peak / 0.7 - 1.0).abs() < 0.06, "{peak}");
    // and its shape is as round along the axes as between them
    let at = |d: [f64; 3]| {
        let long = norm(d);
        (0..200)
            .map(|i| 0.4 + 0.5 * i as f64 / 200.0)
            .map(|r| {
                let p = d.map(|d| ((d / long * r + 1.0) * 24.0) as usize);
                (g.cells[(p[2] * n + p[1]) * n + p[0]][0], r)
            })
            .fold((0.0, 0.0), |a, b| if b.0 > a.0 { b } else { a })
            .1
    };
    let (a, b) = (at([1.0, 0.0, 0.0]), at([1.0, 1.0, 1.0]));
    assert!((a - b).abs() < 0.06, "{a} {b}");
}
#[test]
fn a_boundary_between_gases_at_rest_stays_sharp() {
    // the same pressure and no motion: nothing goes through, whatever the densities
    let f = waves(
        &[1.0, 0.0, 0.3, 0.0, 0.7, 1.0],
        &[1e-4, 0.0, -2.0, 0.0, 0.7, 0.0],
        0,
        5.0 / 3.0,
    );
    assert_eq!(f, [0.0, 0.7, 0.0, 0.0, 0.0, 0.0]);
}
#[test]
fn two_clouds_begin_as_they_should() {
    let m = Meeting {
        m: [0.03, 0.01],
        r: [1.0, 0.5],
        gamma: 5.0 / 3.0,
        near: 0.4,
        fast: 1.0,
        apart: 1.3,
    };
    let [(a, u), (b, v)] = m.starts();
    for c in 0..3 {
        assert!(
            (0.03 * a[c] + 0.01 * b[c]).abs() < 1e-15 && (0.03 * u[c] + 0.01 * v[c]).abs() < 1e-15
        );
    }
    let (d, w) = (b[0] - a[0], [v[0] - u[0], v[1] - u[1]]);
    // from rest far away, and points would pass at 0.6
    assert!((0.5 * (w[0] * w[0] + w[1] * w[1]) - 0.04 / d).abs() < 1e-15);
    let h = d * w[1];
    assert!((h * h / (2.0 * 0.04) - 0.6).abs() < 1e-12);
    let g = m.gas(32);
    let s = g.sums();
    assert!((s.mass - 0.04).abs() < 1e-5 && (s.first - 0.03).abs() < 1e-5 && norm(s.push) < 1e-12);
    // what holds both together and what pulls between them: −(3/(5 − n))m²/R for each, and −m₁m₂/d
    let bound = -(6.0 / 7.0) * (0.03f64.powi(2) + 0.01f64.powi(2) / 0.5) - 0.0003 / d;
    assert!((s.bound / bound - 1.0).abs() < 0.01, "{} {bound}", s.bound);
}
