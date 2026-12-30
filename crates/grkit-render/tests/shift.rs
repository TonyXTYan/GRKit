//! Checks of `shift`: the static, Schwarzschild and flat (pure SR) limits of the camera's redshift, the
//! Novikov–Thorne flux against its defining integral, and the blackbody colours.

use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use grkit_render::shift::{
    blackbody_xyz, cie_xyz, isco, page_thorne, planck_lambda, BlackbodyTable, Camera, Frame,
    KerrPoint, Stationary,
};
use srkit_core::kinematics::doppler_factor;
use srkit_core::Vec3;

fn rng(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}

fn unit(seed: &mut u64) -> [f64; 3] {
    loop {
        let v = [
            2.0 * rng(seed) - 1.0,
            2.0 * rng(seed) - 1.0,
            2.0 * rng(seed) - 1.0,
        ];
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n > 0.1 && n <= 1.0 {
            return [v[0] / n, v[1] / n, v[2] / n];
        }
    }
}

/// A static camera sees the whole sky shifted by `1/√(−g_tt)`, whatever the direction: the composition of
/// aberration, the ZAMO-to-static Doppler factor and `(1 − ωλ)/α` must cancel every direction dependence. At
/// `a = 0` this is Schwarzschild's `1/√(1 − 2M/r)`.
#[test]
fn static_camera_sees_uniform_sky_shift() {
    let mut seed = 3u64;
    let mut worst = 0f64;
    let mut n = 0;
    for &a in &[0.0f64, 0.5, 0.9, 0.998] {
        for &r in &[2.5f64, 3.0, 6.0, 20.0, 1e3] {
            for &th_deg in &[10.0f64, 45.0, 80.0, 90.0] {
                let th = th_deg.to_radians();
                let p = KerrPoint::new(a, r, th);
                if p.minus_gtt() <= 0.0 || p.del <= 0.0 {
                    assert!(Camera::new(p, Frame::Static, [0.0; 3]).is_none() || p.del <= 0.0);
                    continue;
                }
                let cam = Camera::new(p, Frame::Static, [0.0; 3]).unwrap();
                let want = 1.0 / p.minus_gtt().sqrt();
                if a == 0.0 {
                    assert!((want - 1.0 / (1.0 - 2.0 / r).sqrt()).abs() <= 1e-15 * want);
                }
                let hole = Hole::new(a);
                let st = Station::new(&hole, r, th);
                for _ in 0..40 {
                    let px = cam.pixel(unit(&mut seed));
                    let (fate, tr) = trace(&hole, &st, px.d_zamo);
                    if let Fate::Sky { .. } = fate {
                        let g = cam.g(&px, tr.lambda, &Stationary::INFINITY);
                        worst = worst.max((g - want).abs() / want);
                        n += 1;
                    }
                }
            }
        }
    }
    println!("{n} pixels: worst |g − 1/√(−g_tt)| relative {worst:e}");
    assert!(n > 1500 && worst < 1e-13);
}

/// Far from the hole (`r = 10¹⁵`, so `α = 1 − 10⁻¹⁵`), a camera moving at `β` relative to the ZAMO sees the sky at
/// SRKit's Doppler factor. Here SRKit is called in the camera's own frame (the source moves at `−β`, the photon
/// travels along `−d_cam`), with no aberration step, so it checks the code's ZAMO-frame route independently.
#[test]
fn flat_limit_is_srkit_doppler() {
    let mut seed = 9u64;
    let mut worst = 0f64;
    for &a in &[0.0f64, 0.7] {
        for _ in 0..400 {
            let speed = 0.95 * rng(&mut seed);
            let b = unit(&mut seed);
            let beta = [speed * b[0], speed * b[1], speed * b[2]];
            let th = 0.1 + 2.9 * rng(&mut seed);
            let r = 1e15;
            let cam = Camera::new(KerrPoint::new(a, r, th), Frame::Zamo, beta).unwrap();
            let d = unit(&mut seed);
            let px = cam.pixel(d);
            let hole = Hole::new(a);
            let st = Station::new(&hole, r, th);
            let (_, tr) = trace(&hole, &st, px.d_zamo);
            let g = cam.g(&px, tr.lambda, &Stationary::INFINITY);
            let sr = doppler_factor(
                Vec3::new(-beta[0], -beta[1], -beta[2]),
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(-d[0], -d[1], -d[2]),
            )
            .unwrap();
            worst = worst.max((g - sr).abs() / sr);
        }
    }
    println!("worst |g − SRKit Doppler| relative {worst:e}");
    assert!(worst < 2e-14);
}

/// A static-frame camera with a boost: the factor is the static observer's `1/√(−g_tt)` times the SR Doppler
/// factor in the static frame, whatever the spin. Checks the two-step composition (with its Wigner rotation).
#[test]
fn boosted_static_camera_factorises() {
    let mut seed = 21u64;
    let mut worst = 0f64;
    let mut n = 0;
    for &a in &[0.3f64, 0.9] {
        for &(r, th) in &[(5.0f64, 1.2f64), (12.0, 0.4), (40.0, 1.57)] {
            let p = KerrPoint::new(a, r, th);
            let hole = Hole::new(a);
            let st = Station::new(&hole, r, th);
            for _ in 0..60 {
                let speed = 0.9 * rng(&mut seed);
                let b = unit(&mut seed);
                let beta = [speed * b[0], speed * b[1], speed * b[2]];
                let cam = Camera::new(p, Frame::Static, beta).unwrap();
                let d = unit(&mut seed);
                let px = cam.pixel(d);
                let (fate, tr) = trace(&hole, &st, px.d_zamo);
                let Fate::Sky { .. } = fate else { continue };
                let g = cam.g(&px, tr.lambda, &Stationary::INFINITY);
                let dop = doppler_factor(
                    Vec3::new(-beta[0], -beta[1], -beta[2]),
                    Vec3::new(0.0, 0.0, 0.0),
                    Vec3::new(-d[0], -d[1], -d[2]),
                )
                .unwrap();
                let want = dop / p.minus_gtt().sqrt();
                worst = worst.max((g - want).abs() / want);
                n += 1;
            }
        }
    }
    println!("{n} pixels: worst relative {worst:e}");
    assert!(n > 200 && worst < 1e-13);
}

/// Page & Thorne's closed form against the conservation-law integral it solves,
/// `F = −Ω_{,r} / (4π r (E − ΩL)²) ∫_{r_isco}^r (E − ΩL) L_{,r} dr` (per unit `Ṁ`), with `E, L, Ω` and their
/// derivatives from grkit-metric's metric-only circular orbits (dual numbers) and adaptive Gauss–Kronrod.
#[test]
fn page_thorne_matches_its_integral() {
    use grkit_metric::circular::{energy_momentum, omega};
    use grkit_metric::kerr_newman::KerrNewman;
    use grkit_metric::real::Dual;
    use grkit_render::kerr::quad::integrate;
    let mut worst = 0f64;
    for &a in &[0.0f64, 0.3, 0.7, 0.9, 0.998] {
        let kn = KerrNewman::kerr(1.0, a);
        let r0 = isco(a);
        let elo = |r: f64| -> (f64, f64, f64, f64, f64) {
            let (e, l) = energy_momentum(&kn, Dual::var(r), true);
            let w = omega(&kn, Dual::var(r), true);
            (e.v, l.v, l.d, w.v, w.d)
        };
        for &k in &[1.01f64, 1.2, 1.5, 2.0, 3.0, 10.0, 100.0] {
            let r = r0 * k;
            let (iv, _, _) = integrate(
                |x| {
                    let (e, l, dl, w, _) = elo(x);
                    (e - w * l) * dl
                },
                r0,
                r,
                1e-14,
            );
            let (e, l, _, w, dw) = elo(r);
            let f = -dw / (4.0 * core::f64::consts::PI * r * (e - w * l) * (e - w * l)) * iv;
            let pt = page_thorne(a, r);
            worst = worst.max((pt - f).abs() / f);
        }
    }
    println!("worst |Page–Thorne − integral| relative {worst:e}");
    assert!(worst < 1e-9);
}

#[test]
fn page_thorne_far_field_is_newtonian() {
    // F → 3Ṁ/(8π r³) (1 − √(r_isco/r)) as r → ∞ … to leading order 3/(8π r³)
    for &a in &[-0.9f64, 0.0, 0.9] {
        let r = 1e8;
        let f = page_thorne(a, r) * 8.0 * core::f64::consts::PI * r * r * r / 3.0;
        assert!((f - 1.0).abs() < 1e-3, "a = {a}: {f}");
    }
}

/// The coincident-root limits of the heating integral at signed extremality.
#[test]
fn page_thorne_exact_extremal_spins() {
    use grkit_render::kerr::quad::integrate;
    use grkit_render::shift::Disc;
    let pi = core::f64::consts::PI;
    for a in [-1.0_f64, 1.0] {
        let r0 = isco(a);
        let x0 = r0.sqrt();
        assert_eq!(page_thorne(a, r0), 0.0);
        let adjacent = f64::from_bits(r0.to_bits() + 1);
        let flux = page_thorne(a, adjacent);
        assert!(flux.is_finite() && flux > 0.0, "spin {a}: {flux}");
        if a > 0.0 {
            assert!((flux - 1.0 / (12.0 * pi)).abs() < 1e-14);
            assert!((page_thorne(a, 1.0 + 2e-12) - 0.026_525_823_848_515_1).abs() < 1e-14);
            assert!((page_thorne(a, 12.0) - 3.747_287_905_26e-5).abs() < 1e-15);
        } else {
            assert!((page_thorne(a, 12.0) - 3.068_351_066_32e-6).abs() < 1e-15);
        }
        for r in [r0 * 1.01, r0 * 1.2, r0 * 2.0, r0 * 12.0] {
            let x = r.sqrt();
            let (br, _, _) = integrate(
                |u| {
                    if a > 0.0 {
                        (u - 1.0) * (u + 3.0) / (u * (u + 2.0))
                    } else {
                        (u + 1.0) * (u - 3.0) / (u * (u - 2.0))
                    }
                },
                x0,
                x,
                1e-14,
            );
            let d = if a > 0.0 {
                (x - 1.0).powi(2) * (x + 2.0)
            } else {
                (x + 1.0).powi(2) * (x - 2.0)
            };
            let reference = 3.0 * br / (8.0 * pi * x.powi(4) * d);
            let got = page_thorne(a, r);
            assert!(got > 0.0 && (got / reference - 1.0).abs() < 1e-10);
            // At fixed r outside the ISCO, the subextremal formula tends
            // to this value; do not demand uniform convergence at the edge.
            if r >= 2.0 * r0 {
                let near = page_thorne(a * (1.0 - 1e-8), r);
                assert!((near / got - 1.0).abs() < 2e-3, "{a}, {r}: {near} vs {got}");
            }
        }
        let disc = Disc::new(a, r0, 20.0 * r0, 1000.0);
        assert_eq!(disc.temperature(r0), 0.0);
        assert!(disc.temperature(adjacent).is_finite() && disc.temperature(adjacent) > 0.0);
        let t = disc.temperature(2.0 * r0);
        assert!(
            t.is_finite() && t > 0.0 && t <= 1000.0 * (1.0 + 1e-10),
            "spin {a}: {t}"
        );
    }
}

/// Negative spins (`a < 0`) represent retrograde orbits (`Ω > 0` against a hole spinning in `−φ`): `isco(a)` must
/// give the retrograde ISCO, `page_thorne(a, r)` must stay positive and match the conservation-law integral, and
/// `Disc` must peak at `t_peak`.
#[test]
fn retrograde_negative_spin_isco_page_thorne_and_disc() {
    use grkit_metric::circular::{energy_momentum, omega};
    use grkit_metric::kerr_newman::KerrNewman;
    use grkit_metric::real::Dual;
    use grkit_render::kerr::quad::integrate;
    use grkit_render::shift::{keplerian, Disc};

    let mut worst = 0f64;
    for &a in &[-0.5f64, -0.9, -0.998] {
        // A +φ orbit around spin a < 0 is symmetric to a −φ (retrograde) orbit around spin |a| > 0.
        let kn = KerrNewman::kerr(1.0, -a);
        let r0 = isco(a);
        let r0_ref = kn.isco_kerr(false);
        assert!(
            (r0 - r0_ref).abs() < 1e-13 * r0_ref,
            "a = {a}: isco {r0} vs {r0_ref}"
        );
        assert!(
            keplerian(a, r0).is_some(),
            "a = {a}: ISCO outside photon orbit"
        );

        let elo = |r: f64| -> (f64, f64, f64, f64, f64) {
            let (e, l) = energy_momentum(&kn, Dual::var(r), false);
            let w = omega(&kn, Dual::var(r), false);
            (e.v, l.v, l.d, w.v, w.d)
        };
        for &k in &[1.01f64, 1.2, 1.5, 2.0, 5.0, 50.0] {
            let r = r0 * k;
            let (iv, _, _) = integrate(
                |x| {
                    let (e, l, dl, w, _) = elo(x);
                    (e - w * l) * dl
                },
                r0,
                r,
                1e-14,
            );
            let (e, l, _, w, dw) = elo(r);
            let f = -dw / (4.0 * core::f64::consts::PI * r * (e - w * l) * (e - w * l)) * iv;
            let pt = page_thorne(a, r);
            assert!(pt > 0.0 && pt.is_finite(), "a = {a}, r = {r}: pt = {pt}");
            worst = worst.max((pt - f).abs() / f);
        }

        let disc = Disc::new(a, 0.0, 25.0, 10_000.0);
        assert!((disc.r_in - r0).abs() < 1e-14);
        assert_eq!(disc.temperature(r0 * 0.99), 0.0);
        let mut t_max = 0.0f64;
        for i in 1..200 {
            let r = r0 + (25.0 - r0) * (i as f64 / 200.0);
            let t = disc.temperature(r);
            assert!(t > 0.0 && t.is_finite(), "a = {a}, r = {r}: T = {t}");
            t_max = t_max.max(t);
        }
        assert!(
            (t_max - 10_000.0).abs() < 20.0,
            "a = {a}: peak T {t_max} vs 10000"
        );
    }
    println!("retrograde Page–Thorne worst relative error {worst:e}");
    assert!(worst < 1e-9);
}

/// The Planckian locus at 6500 K: CIE 1931 (x, y) = (0.3135, 0.3236) (tabulated, e.g. Wyszecki & Stiles); the
/// Gaussian fit of the colour-matching functions is good to about 1e-3 in chromaticity.
#[test]
fn blackbody_chromaticity() {
    for &(t, x0, y0) in &[
        (6500.0, 0.3135, 0.3236),
        (3000.0, 0.4369, 0.4041),
        (10000.0, 0.2807, 0.2884),
    ] {
        let c = blackbody_xyz(t);
        let s = c[0] + c[1] + c[2];
        let (x, y) = (c[0] / s, c[1] / s);
        println!("{t} K: x {x:.4} y {y:.4} (want {x0} {y0})");
        assert!((x - x0).abs() < 3e-3 && (y - y0).abs() < 3e-3);
    }
}

/// Liouville: the spectrum `g³ B_ν(ν/g; T)` is the blackbody at `gT`. Integrated through the colour-matching
/// functions here in frequency, independently of `blackbody_xyz` (which works in wavelength); and its bolometric
/// integral is `g⁴` times the emitted one.
#[test]
fn liouville_gives_blackbody_at_gt() {
    let c = 299_792_458.0;
    let k = 1.380_649e-23;
    let h = 6.626_070_15e-34;
    let b_nu = |nu: f64, t: f64| {
        let x = h * nu / (k * t);
        if x > 700.0 {
            0.0
        } else {
            nu * nu * nu / libm::expm1(x)
        }
    };
    for &t in &[3000.0f64, 6000.0, 20000.0] {
        for &g in &[0.4f64, 0.8, 1.3, 2.5] {
            // Y of g³ B_ν(ν/g; T) over ν, and Y of the blackbody at gT from the wavelength table
            let mut y_shift = 0.0;
            let n = 4000;
            let (l0, l1) = (360.0f64, 830.0f64);
            for i in 0..n {
                let l = l0 + (l1 - l0) * (i as f64 + 0.5) / n as f64;
                let nu = c / (l * 1e-9);
                let dnu = c / (l * 1e-9) / l * (l1 - l0) / n as f64; // |dν/dλ| dλ
                y_shift += g * g * g * b_nu(nu / g, t) * cie_xyz(l)[1] * dnu;
            }
            let mut y_bb = 0.0;
            for i in 0..n {
                let l = l0 + (l1 - l0) * (i as f64 + 0.5) / n as f64;
                let nu = c / (l * 1e-9);
                let dnu = c / (l * 1e-9) / l * (l1 - l0) / n as f64;
                y_bb += b_nu(nu, g * t) * cie_xyz(l)[1] * dnu;
            }
            assert!((y_shift - y_bb).abs() < 1e-12 * y_bb, "{t} {g}");
            // and in wavelength (the table's units differ by a constant; compare ratios between g and 1)
            let ratio_nu = y_bb / {
                let mut y1 = 0.0;
                for i in 0..n {
                    let l = l0 + (l1 - l0) * (i as f64 + 0.5) / n as f64;
                    let nu = c / (l * 1e-9);
                    let dnu = c / (l * 1e-9) / l * (l1 - l0) / n as f64;
                    y1 += b_nu(nu, t) * cie_xyz(l)[1] * dnu;
                }
                y1
            };
            let ratio_l = blackbody_xyz(g * t)[1] / blackbody_xyz(t)[1];
            assert!(
                (ratio_nu - ratio_l).abs() < 1e-5 * ratio_l,
                "{t} {g}: {ratio_nu} {ratio_l}"
            );
            // bolometric: ∫ g³ B_ν(ν/g) dν = g⁴ ∫ B_ν dν
            let bol = |f: &dyn Fn(f64) -> f64| {
                let mut s = 0.0;
                let m = 20000;
                let numax = 60.0 * k * t * g.max(1.0) / h;
                for i in 0..m {
                    let nu = numax * (i as f64 + 0.5) / m as f64;
                    s += f(nu) * numax / m as f64;
                }
                s
            };
            let b_emit = bol(&|nu| b_nu(nu, t));
            let b_obs = bol(&|nu| g * g * g * b_nu(nu / g, t));
            let g4 = g * g * g * g;
            assert!(
                (b_obs / b_emit - g4).abs() < 1e-6 * g4,
                "{}",
                b_obs / b_emit
            );
        }
    }
    // planck_lambda is Planck's law in wavelength: the Wien peak λ T = 2.897771955e-3 m K
    let t = 5000.0;
    let (mut best, mut lb) = (0.0, 0.0);
    for i in 0..200_000 {
        let l = 300e-9 + i as f64 * 1e-11;
        let b = planck_lambda(l, t);
        if b > best {
            best = b;
            lb = l;
        }
    }
    assert!((lb * t - 2.897_771_955e-3).abs() < 1e-7);
}

#[test]
fn blackbody_table_interpolation() {
    let bb = BlackbodyTable::new();
    let mut worst = 0f64;
    let mut worst_c = 0f64;
    for i in 0..500 {
        let t = 1000.0 * libm::pow(100.0, i as f64 / 499.0);
        let exact = blackbody_xyz(t);
        let tab = bb.rgby(t);
        worst = worst.max((tab[3] - exact[1]).abs() / exact[1]);
        let c = grkit_render::shift::xyz_to_linear_srgb(exact);
        for k in 0..3 {
            worst_c = worst_c.max((tab[k] - c[k]).abs() / exact[1]);
        }
    }
    println!("table: luminance worst relative {worst:e}, colour worst (per Y) {worst_c:e}");
    assert!(worst < 5e-5 && worst_c < 2e-4);
}
