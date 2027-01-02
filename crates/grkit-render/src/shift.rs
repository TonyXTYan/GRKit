//! Frequency shift and brightness of light between two observers in Kerr (Schwarzschild at `a = 0`), with
//! blackbody colour. Boyer–Lindquist coordinates, `G = c = M = 1`, signature `(−,+,+,+)`.
//!
//! # Redshift factor
//!
//! A photon of four-momentum `p` is seen by an observer of four-velocity `u` at the frequency `ν ∝ −p·u`, so the
//! ratio of received to emitted frequency is
//!
//! ```text
//! g = ν_obs / ν_emit = (p·u_obs) / (p·u_emit).
//! ```
//!
//! Kerr is stationary and axisymmetric, so `E = −p_t` and `L = p_φ` are conserved along the ray. For an observer
//! that is *stationary* (`u = uᵗ (∂_t + Ω ∂_φ)`, no `r` or `θ` motion), `−p·u = uᵗ (E − Ω L) = uᵗ E (1 − Ω λ)`
//! with `λ = L/E`, so between two stationary observers
//!
//! ```text
//! g = uᵗ_obs (1 − Ω_obs λ) / [uᵗ_emit (1 − Ω_emit λ)],
//! ```
//!
//! independent of the Carter constant and of the signs of `p_r`, `p_θ`. Normalisation `u·u = −1` gives, with the
//! ZAMO lapse `α`, frame-dragging rate `ω` and cylindrical radius `ϖ`,
//!
//! ```text
//! (uᵗ)⁻² = α² − ϖ² (Ω − ω)²,     the observer's speed relative to the ZAMO being v_φ = ϖ (Ω − ω) / α.
//! ```
//!
//! Special cases: the ZAMO (`Ω = ω`, `uᵗ = 1/α`), the static observer (`Ω = 0`, `uᵗ = 1/√(−g_tt)`, only outside the
//! ergosurface), a static source at infinity (`uᵗ = 1`, `Ω = 0`), and the prograde Keplerian circular orbit in
//! the equatorial plane, `Ω = 1/(r^{3/2} + a)`, `uᵗ = (r^{3/2} + a) / (r^{3/4} √(r^{3/2} − 3 r^{1/2} + 2a))`
//! (Bardeen, Press & Teukolsky 1972).
//!
//! A camera that moves relative to a stationary frame by a velocity `β` (any direction) sees that frame's
//! frequency multiplied by the special-relativistic Doppler factor, computed here by SRKit's
//! `srkit_core::kinematics::doppler_factor` in the stationary observer's local Lorentz frame. So the pure-SR limit
//! (`M → 0`) is SRKit's Doppler factor by construction.
//!
//! # Brightness
//!
//! Along a ray in vacuum, `I_ν / ν³` is invariant (Liouville's theorem; photon number in phase space). Hence the
//! specific intensity received at frequency `ν` is `I_ν,obs(ν) = g³ I_ν,emit(ν/g)`, and integrating over `ν`
//! the bolometric intensity is `I_obs = g⁴ I_emit`. Surface brightness changes only through `g`: the change in a
//! source's apparent size from lensing is in the sky remap itself, not in the intensity.
//!
//! For a blackbody source of temperature `T`, `g³ B_ν(ν/g; T) = B_ν(ν; gT)` exactly, so the observer sees a
//! blackbody of temperature `gT`. The colour of a pixel is that spectrum through the CIE 1931 colour-matching
//! functions (the multi-lobe Gaussian fit of Wyman, Sloan & Shirley 2013, *JCGT* 2(2)), converted to linear sRGB
//! (D65). The colour carries both the hue shift and the change in luminance `Y(gT)/Y(T)`, which in the visible band
//! is not `g⁴`: a red-shifted Wien tail dims much faster.
//!
//! # Accretion disc
//!
//! The thin disc's flux is Novikov–Thorne in the closed form of Page & Thorne (1974): with `x = √r`, `x₀ = √r_isco`
//! and `x₁, x₂, x₃` the roots of `x³ − 3x + 2a = 0`,
//!
//! ```text
//! F(r)/Ṁ = 3 / (8π x⁴ (x³ − 3x + 2a)) [x − x₀ − (3a/2) ln(x/x₀) − Σᵢ 3(xᵢ − a)² / (xᵢ (xᵢ − xⱼ)(xᵢ − xₖ)) ln((x − xᵢ)/(x₀ − xᵢ))],
//! ```
//!
//! which the tests compare with the conservation-law integral it comes from,
//! `F = −Ṁ Ω_{,r} / (4π r (E − ΩL)²) ∫_{r_isco}^r (E − ΩL) L_{,r} dr`. Each disc element radiates as a blackbody
//! at `T(r) ∝ F^{1/4}`, isotropically in its own frame (no limb darkening).

use srkit_core::kinematics::{aberrate, compose_velocities, doppler_factor};
use srkit_core::Vec3;

/// Kerr metric functions at one point `(r, θ)` (BL, unit mass).
#[derive(Clone, Copy, Debug)]
pub struct KerrPoint {
    /// spin
    pub a: f64,
    /// BL radius
    pub r: f64,
    /// `sin θ`
    pub s: f64,
    /// `Σ = r² + a² cos²θ`
    pub sig: f64,
    /// `Δ = r² − 2r + a²`
    pub del: f64,
    /// ZAMO lapse `α = √(ΣΔ/A)`
    pub alpha: f64,
    /// frame dragging `ω = 2ar/A`
    pub omega: f64,
    /// cylindrical radius `ϖ = √(A/Σ) sin θ`
    pub varpi: f64,
}

impl KerrPoint {
    /// The point `(r, θ)` around a hole of spin `a`.
    pub fn new(a: f64, r: f64, theta: f64) -> Self {
        let (s, u) = (libm::sin(theta), libm::cos(theta));
        let sig = r * r + a * a * u * u;
        let del = r * r - 2.0 * r + a * a;
        let big = (r * r + a * a) * (r * r + a * a) - a * a * del * s * s;
        KerrPoint {
            a,
            r,
            s,
            sig,
            del,
            alpha: (sig * del / big).sqrt(),
            omega: 2.0 * a * r / big,
            varpi: (big / sig).sqrt() * s,
        }
    }

    /// `−g_tt = 1 − 2r/Σ`, positive outside the ergosurface.
    pub fn minus_gtt(&self) -> f64 {
        1.0 - 2.0 * self.r / self.sig
    }
}

/// A stationary observer or emitter: `u = uᵗ (∂_t + Ω ∂_φ)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stationary {
    /// `uᵗ`
    pub ut: f64,
    /// angular velocity `Ω = dφ/dt`
    pub omega: f64,
}

impl Stationary {
    /// A static source or observer at infinity.
    pub const INFINITY: Stationary = Stationary {
        ut: 1.0,
        omega: 0.0,
    };

    /// The observer rotating at `Ω` at the point `p`; `None` where that worldline is not timelike.
    pub fn at(p: &KerrPoint, omega: f64) -> Option<Self> {
        let dv = p.varpi * (omega - p.omega);
        let n = (p.alpha - dv) * (p.alpha + dv);
        (n > 0.0).then(|| Stationary {
            ut: 1.0 / n.sqrt(),
            omega,
        })
    }

    /// The zero-angular-momentum observer at `p` (exists everywhere outside the horizon).
    pub fn zamo(p: &KerrPoint) -> Self {
        Stationary {
            ut: 1.0 / p.alpha,
            omega: p.omega,
        }
    }

    /// The static observer at `p`; `None` inside the ergosurface.
    pub fn static_at(p: &KerrPoint) -> Option<Self> {
        let n = p.minus_gtt();
        (n > 0.0).then(|| Stationary {
            ut: 1.0 / n.sqrt(),
            omega: 0.0,
        })
    }

    /// `−p·u / E = uᵗ (1 − Ω λ)` for a photon of `λ = L/E`: the frequency this observer measures per unit
    /// conserved energy.
    pub fn energy_per_e(&self, lambda: f64) -> f64 {
        self.ut * (1.0 - self.omega * lambda)
    }

    /// Speed relative to the ZAMO at `p`, along `e_φ`: `v = ϖ (Ω − ω)/α`.
    pub fn v_zamo(&self, p: &KerrPoint) -> f64 {
        p.varpi * (self.omega - p.omega) / p.alpha
    }
}

/// `g = ν_obs/ν_emit` between two stationary observers for a photon of `λ = L/E`.
pub fn g_stationary(obs: &Stationary, emit: &Stationary, lambda: f64) -> f64 {
    obs.energy_per_e(lambda) / emit.energy_per_e(lambda)
}

/// Prograde Keplerian circular orbit in the equatorial plane at BL radius `r` (spin `a`, prograde for `a ≥ 0`):
/// `Ω = 1/(r^{3/2} + a)`, `uᵗ = (r^{3/2} + a)/(r^{3/4} √(r^{3/2} − 3 r^{1/2} + 2a))`. `None` inside the prograde
/// photon orbit, where no timelike circular orbit exists.
pub fn keplerian(a: f64, r: f64) -> Option<Stationary> {
    let sr = r.sqrt();
    let r32 = r * sr;
    let n = r32 - 3.0 * sr + 2.0 * a;
    (n > 0.0).then(|| Stationary {
        ut: (r32 + a) / (libm::pow(r, 0.75) * n.sqrt()),
        omega: 1.0 / (r32 + a),
    })
}

/// ISCO radius in the signed-`a` convention of [`keplerian`] and [`page_thorne`] (`Ω = 1/(r^{3/2} + a) > 0`;
/// prograde for `a ≥ 0`, retrograde for `a < 0`, Bardeen, Press & Teukolsky 1972).
pub fn isco(a: f64) -> f64 {
    let z1 = 1.0 + libm::cbrt(1.0 - a * a) * (libm::cbrt(1.0 + a) + libm::cbrt(1.0 - a));
    let z2 = (3.0 * a * a + z1 * z1).sqrt();
    let s = if a >= 0.0 { -1.0 } else { 1.0 };
    3.0 + z2 + s * ((3.0 - z1) * (3.0 + z1 + 2.0 * z2)).sqrt()
}

/// The frame a camera's velocity is given in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Frame {
    /// the local ZAMO
    Zamo,
    /// the local static observer (outside the ergosurface only)
    Static,
}

/// A camera at a point: a stationary reference frame and the camera's velocity `beta` relative to it, as
/// components on the ZAMO triad `(e_r, e_θ, e_φ)` (the static frame's triad is the ZAMO triad boosted along `e_φ`).
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    /// metric at the camera
    pub p: KerrPoint,
    /// the reference frame
    pub frame: Frame,
    /// velocity relative to the reference frame
    pub beta: [f64; 3],
    v_frame: f64,
}

/// What a camera sees along one pixel.
#[derive(Clone, Copy, Debug)]
pub struct Pixel {
    /// unit viewing direction in the ZAMO frame (towards the source), components on `(e_r, e_θ, e_φ)`
    pub d_zamo: [f64; 3],
    /// `ν_camera / ν_ZAMO` for this photon
    pub doppler: f64,
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

impl Camera {
    /// `None` if the static frame was asked for inside the ergosurface, or `|beta| ≥ 1`.
    pub fn new(p: KerrPoint, frame: Frame, beta: [f64; 3]) -> Option<Self> {
        if beta[0] * beta[0] + beta[1] * beta[1] + beta[2] * beta[2] >= 1.0 {
            return None;
        }
        let v_frame = match frame {
            Frame::Zamo => 0.0,
            Frame::Static => Stationary::static_at(&p)?.v_zamo(&p),
        };
        Some(Camera {
            p,
            frame,
            beta,
            v_frame,
        })
    }

    /// The camera's velocity relative to the ZAMO (composed relativistically with SRKit).
    pub fn beta_zamo(&self) -> [f64; 3] {
        if self.v_frame == 0.0 {
            return self.beta;
        }
        let v =
            compose_velocities(Vec3::new(0.0, 0.0, self.v_frame), v3(self.beta)).expect("|v| < 1");
        [v.x, v.y, v.z]
    }

    /// Carry the camera-frame viewing direction `d_cam` (unit, towards the source) to the ZAMO frame and give the
    /// Doppler factor `ν_camera/ν_ZAMO`. Two exact SR steps (camera → reference frame → ZAMO), so the camera's axes
    /// are the reference frame's boosted by `beta` (the Wigner rotation is kept).
    pub fn pixel(&self, d_cam: [f64; 3]) -> Pixel {
        let mut n = v3(d_cam) * -1.0; // the photon travels along −d
        let mut dop = 1.0;
        for (beta, on) in [
            (v3(self.beta), self.beta != [0.0; 3]),
            (Vec3::new(0.0, 0.0, self.v_frame), self.v_frame != 0.0),
        ] {
            if !on {
                continue;
            }
            // the reference frame moves at −beta relative to the moving observer
            n = aberrate(n, beta * -1.0).expect("|beta| < 1");
            dop *= doppler_factor(Vec3::new(0.0, 0.0, 0.0), beta, n).expect("|beta| < 1");
        }
        Pixel {
            d_zamo: [-n.x, -n.y, -n.z],
            doppler: dop,
        }
    }

    /// `ν_camera / E` for a photon of `λ`: the ZAMO's `(1 − ωλ)/α` times the Doppler factor.
    pub fn energy_per_e(&self, px: &Pixel, lambda: f64) -> f64 {
        px.doppler * Stationary::zamo(&self.p).energy_per_e(lambda)
    }

    /// `g` for a photon of `λ` seen in `px` from a stationary emitter.
    pub fn g(&self, px: &Pixel, lambda: f64, emit: &Stationary) -> f64 {
        self.energy_per_e(px, lambda) / emit.energy_per_e(lambda)
    }
}

/// Novikov–Thorne flux per unit accretion rate, `F(r)/Ṁ`, prograde disc from the ISCO (Page & Thorne 1974,
/// closed form above, with the repeated-root limits for exactly extremal signed spin). Zero at and inside the ISCO. Unit mass.
pub fn page_thorne(a: f64, r: f64) -> f64 {
    let r0 = isco(a);
    if r <= r0 {
        return 0.0;
    }
    let (x, x0) = (r.sqrt(), r0.sqrt());
    // At a = ±1 the roots coincide and the partial fractions cannot be
    // evaluated separately. Cancel the repeated roots in the heating
    // integrand first; its integral is the same function of t = x − x₀
    // at both endpoints (x₀ = 1 for +1, x₀ = 3 for −1):
    //   t − (3/2) log(1+t) + (3/2) log(1+t/3).
    // Use the difference-of-squares form for t and cancel the linear
    // logarithm terms analytically near the edge.
    if a == 1.0 || a == -1.0 {
        let t = (r - r0) / (x + x0);
        let log1pmx = |v: f64| {
            if v < 0.01 {
                let mut term = -v * v;
                let mut sum = 0.0;
                for n in 2..=12 {
                    sum += term / n as f64;
                    term *= -v;
                }
                sum
            } else {
                libm::log1p(v) - v
            }
        };
        let br = 1.5 * (log1pmx(t / 3.0) - log1pmx(t));
        let d = if a > 0.0 {
            t * t * (x + 2.0)
        } else {
            (x + 1.0).powi(2) * (x - 2.0)
        };
        return 3.0 * br / (8.0 * core::f64::consts::PI * x.powi(4) * d);
    }
    let ac = libm::acos(a.clamp(-1.0, 1.0));
    let pi = core::f64::consts::PI;
    let xs = [
        2.0 * libm::cos((ac - pi) / 3.0),
        2.0 * libm::cos((ac + pi) / 3.0),
        -2.0 * libm::cos(ac / 3.0),
    ];
    let mut br = x - x0 - 1.5 * a * libm::log(x / x0);
    for i in 0..3 {
        let (xi, xj, xk) = (xs[i], xs[(i + 1) % 3], xs[(i + 2) % 3]);
        if xi == 0.0 {
            continue; // a = 0: the coefficient's limit is 0
        }
        let c = 3.0 * (xi - a) * (xi - a) / (xi * (xi - xj) * (xi - xk));
        br -= c * libm::log((x - xi) / (x0 - xi));
    }
    3.0 * br / (8.0 * pi * x.powi(4) * (x * x * x - 3.0 * x + 2.0 * a))
}

/// A thin, optically thick prograde disc in the equatorial plane, radiating as a blackbody.
#[derive(Clone, Copy, Debug)]
pub struct Disc {
    /// spin
    pub a: f64,
    /// inner edge (BL radius), at least the ISCO for a Novikov–Thorne disc
    pub r_in: f64,
    /// outer edge
    pub r_out: f64,
    /// peak rest-frame temperature (K)
    pub t_peak: f64,
    f_peak: f64,
}

impl Disc {
    /// The Novikov–Thorne disc of spin `a` between `r_in` (raised to the ISCO if below it) and `r_out`, scaled so
    /// that its hottest ring is at `t_peak` kelvin.
    pub fn new(a: f64, r_in: f64, r_out: f64, t_peak: f64) -> Self {
        let r_in = r_in.max(isco(a));
        // the flux peaks near 1.4–1.6 r_isco for a far below 1, and approaches the ISCO as a → 1; a golden
        // search on ln r between r_in and r_out finds it to f64 rounding of the flux
        let f = |lr: f64| page_thorne(a, libm::exp(lr));
        let (mut lo, mut hi) = (libm::log(r_in), libm::log(r_out.max(r_in * 1.0001)));
        let k = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..200 {
            let (m1, m2) = (hi - k * (hi - lo), lo + k * (hi - lo));
            if f(m1) < f(m2) {
                lo = m1;
            } else {
                hi = m2;
            }
        }
        let mut f_peak = f(0.5 * (lo + hi));
        if a == 1.0 && r_in == 1.0 {
            // The one-sided limiting flux at the extremal prograde ISCO
            // is 1/(12π). The search may round the peak radius back to
            // the boundary, where page_thorne deliberately returns 0.
            f_peak = f_peak.max(1.0 / (12.0 * core::f64::consts::PI));
        }
        Disc {
            a,
            r_in,
            r_out,
            t_peak,
            f_peak,
        }
    }

    /// Rest-frame temperature at `r`, `T_peak (F/F_peak)^{1/4}`; 0 outside the disc.
    pub fn temperature(&self, r: f64) -> f64 {
        if r < self.r_in || r > self.r_out {
            return 0.0;
        }
        self.t_peak * libm::pow((page_thorne(self.a, r) / self.f_peak).max(0.0), 0.25)
    }

    /// The emitter's four-velocity at `r`.
    pub fn emitter(&self, r: f64) -> Option<Stationary> {
        keplerian(self.a, r)
    }
}

// ---- blackbody colour ----

/// Second radiation constant `hc/k` (m K).
pub const C2: f64 = 1.438_776_877e-2;

/// CIE 1931 2° colour-matching functions, multi-lobe fit of Wyman, Sloan & Shirley (2013), `λ` in nm.
pub fn cie_xyz(l: f64) -> [f64; 3] {
    let g = |mu: f64, s1: f64, s2: f64| {
        let t = (l - mu) / if l < mu { s1 } else { s2 };
        libm::exp(-0.5 * t * t)
    };
    [
        1.056 * g(599.8, 37.9, 31.0) + 0.362 * g(442.0, 16.0, 26.7) - 0.065 * g(501.1, 20.4, 26.2),
        0.821 * g(568.8, 46.9, 40.5) + 0.286 * g(530.9, 16.3, 31.1),
        1.217 * g(437.0, 11.8, 36.0) + 0.681 * g(459.0, 26.0, 13.8),
    ]
}

/// Planck's `B_λ` up to the constant `2hc²`: `λ⁻⁵ / (e^{c₂/λT} − 1)`, `λ` in metres.
pub fn planck_lambda(lm: f64, t: f64) -> f64 {
    let x = C2 / (lm * t);
    if x > 700.0 {
        return 0.0;
    }
    1.0 / (lm.powi(5) * libm::expm1(x))
}

/// CIE XYZ of a blackbody at `t` kelvin, in the units of `planck_lambda` integrated over nm (1 nm steps,
/// 360–830 nm, Simpson's rule).
pub fn blackbody_xyz(t: f64) -> [f64; 3] {
    let mut s = [0.0; 3];
    let n = 470;
    for i in 0..=n {
        let l = 360.0 + i as f64;
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        } / 3.0;
        let b = planck_lambda(l * 1e-9, t);
        let c = cie_xyz(l);
        for k in 0..3 {
            s[k] += w * b * c[k];
        }
    }
    s
}

/// CIE XYZ to linear sRGB (D65), IEC 61966-2-1.
pub fn xyz_to_linear_srgb(c: [f64; 3]) -> [f64; 3] {
    [
        3.2406 * c[0] - 1.5372 * c[1] - 0.4986 * c[2],
        -0.9689 * c[0] + 1.8758 * c[1] + 0.0415 * c[2],
        0.0557 * c[0] - 0.2040 * c[1] + 1.0570 * c[2],
    ]
}

/// Blackbody colours tabulated in `ln T` (linear interpolation), 100 K to 10⁷ K.
pub struct BlackbodyTable {
    lt0: f64,
    dlt: f64,
    /// per entry: linear-sRGB colour divided by `Y`, and `ln Y` (both smooth in `ln T`, so linear interpolation of
    /// these is far better than of the colour itself, whose luminance rises like `e^{-hc/λkT}` at low `T`)
    rows: Vec<[f64; 4]>,
}

impl BlackbodyTable {
    /// 4096 entries over 100 K to 10⁷ K in `ln T`; from 1000 K up, measured interpolation error 2e-5 in luminance and
    /// 9e-5 of `Y` in each colour channel (tested; an 8-bit step is 4e-3).
    pub fn new() -> Self {
        let (lt0, lt1, n) = (libm::log(100.0), libm::log(1e7), 4096usize);
        let dlt = (lt1 - lt0) / (n - 1) as f64;
        let rows = (0..n)
            .map(|i| {
                let xyz = blackbody_xyz(libm::exp(lt0 + i as f64 * dlt));
                let c = xyz_to_linear_srgb(xyz);
                let y = xyz[1];
                [c[0] / y, c[1] / y, c[2] / y, libm::log(y)]
            })
            .collect();
        BlackbodyTable { lt0, dlt, rows }
    }

    /// The hue of a blackbody at `t` K: linear sRGB of luminance 1. Below 1000 K, where hardly any of it is visible, it stays the red of that and fades, and it is
    /// black from 350 K down.
    pub fn hue(&self, t: f64) -> [f64; 3] {
        let c = self.rgby(t.max(1000.0));
        let s = ((t - 350.0) / 650.0).clamp(0.0, 1.0);
        let k = s * s * (3.0 - 2.0 * s) / c[3];
        [k * c[0], k * c[1], k * c[2]]
    }

    /// Linear sRGB and luminance `Y` of a blackbody at `t` K (zero below the table, clamped above).
    pub fn rgby(&self, t: f64) -> [f64; 4] {
        if t.is_nan() || t <= 0.0 {
            return [0.0; 4];
        }
        let f = (libm::log(t) - self.lt0) / self.dlt;
        if f < 0.0 {
            return [0.0; 4];
        }
        let i = (f as usize).min(self.rows.len() - 2);
        let w = (f - i as f64).min(1.0);
        let (a, b) = (self.rows[i], self.rows[i + 1]);
        let y = libm::exp(a[3] + w * (b[3] - a[3]));
        [
            y * (a[0] + w * (b[0] - a[0])),
            y * (a[1] + w * (b[1] - a[1])),
            y * (a[2] + w * (b[2] - a[2])),
            y,
        ]
    }
}

impl Default for BlackbodyTable {
    fn default() -> Self {
        BlackbodyTable::new()
    }
}

/// How a renderer turns `g` into brightness and colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shade {
    /// rest-frame colours, no shift (for comparison)
    None,
    /// bolometric: rest colour times `g⁴`
    Bolometric,
    /// blackbody seen at `gT`: hue and visible-band luminance both shift
    Blackbody,
    /// the [`hue`](BlackbodyTable::hue) of a blackbody at `gT`, as bright as at rest (for comparison)
    Hue,
}
