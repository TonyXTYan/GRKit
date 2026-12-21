//! Numerical-relativity data from the SXS catalogue: the first **data** method. Not solved here.
//!
//! Each run is shipped as three small files in `data/sxs/` (made by `tools/sxs/sxs_import.py` from the
//! catalogue's Zenodo records, CC-BY 4.0; see `data/sxs/ATTRIBUTION.md`):
//!
//! - `<id>.json`: masses, spins, remnant (mass, spin, velocity), times, provenance and the import checks;
//! - `<id>_modes.csv`: the strain modes `r h_lm / M` (extrapolated, order N = 2) as amplitude and unwrapped phase
//!   against retarded time, `m > 0` only (the runs are non-precessing, so `h_{l,−m} = (−1)^l h̄_lm`), from the
//!   end of junk radiation (the reference time) to 120 M after the peak, about 0.2 rad of (2,2) phase per sample;
//! - `<id>_horizons.csv`: apparent-horizon centres (simulation coordinates, so gauge-dependent), Christodoulou
//!   masses and spins along z, for the two holes (`AhA`, `AhB`) and the common horizon (`AhC`), against
//!   simulation coordinate time. That time is not the waveform's retarded time; the two are not aligned here.
//!
//! Values between samples are by a Lagrange cubic through the four nearest samples, the same rule the import
//! script used to measure the downsampling error (recorded per mode in the run's checks).

use crate::json::Json;
use crate::method::{Evaluation, Kind, Method, MethodInfo, Source};
use core::f64::consts::PI;
use std::path::{Path, PathBuf};

/// Where the shipped runs are.
pub fn data_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("data")
        .join("sxs")
}

/// The runs shipped with the crate.
pub const RUNS: [&str; 2] = ["SXS:BBH:0180", "SXS:BBH:0305"];

/// Lagrange cubic through the four samples nearest `x` (value, derivative). NaN outside `[xs[0], xs[n−1]]`.
pub fn cubic4(xs: &[f64], ys: &[f64], x: f64) -> (f64, f64) {
    let n = xs.len();
    if n < 4 || !(x >= xs[0] && x <= xs[n - 1]) {
        return (f64::NAN, f64::NAN);
    }
    let j = xs.partition_point(|&v| v < x);
    let i = j.saturating_sub(2).min(n - 4);
    let (xx, yy) = (&xs[i..i + 4], &ys[i..i + 4]);
    let (mut v, mut d) = (0.0, 0.0);
    for a in 0..4 {
        let mut l = 1.0;
        let mut dl = 0.0;
        for b in 0..4 {
            if a == b {
                continue;
            }
            let den = xx[a] - xx[b];
            dl = dl * (x - xx[b]) / den + l / den;
            l *= (x - xx[b]) / den;
        }
        v += yy[a] * l;
        d += yy[a] * dl;
    }
    (v, d)
}

/// One strain mode `r h_lm / M = A(t) e^{iφ(t)}`, `m > 0`.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    /// ℓ
    pub l: i32,
    /// m (> 0)
    pub m: i32,
    /// Retarded time samples (M).
    pub t: Vec<f64>,
    /// Amplitude.
    pub amp: Vec<f64>,
    /// Unwrapped phase.
    pub phase: Vec<f64>,
}

impl Mode {
    /// `(Re h, Im h)` at `t`; NaN outside the samples.
    pub fn at(&self, t: f64) -> [f64; 2] {
        let a = cubic4(&self.t, &self.amp, t).0;
        let p = cubic4(&self.t, &self.phase, t).0;
        [a * libm::cos(p), a * libm::sin(p)]
    }
    /// `|ḣ|² = Ȧ² + A²φ̇²` at `t`.
    pub fn hdot2(&self, t: f64) -> f64 {
        let (a, da) = cubic4(&self.t, &self.amp, t);
        let (_, dp) = cubic4(&self.t, &self.phase, t);
        da * da + a * a * dp * dp
    }
}

/// One apparent horizon's track.
#[derive(Clone, Debug, PartialEq)]
pub struct Horizon {
    /// `AhA`, `AhB` (the two holes) or `AhC` (the common horizon).
    pub name: String,
    /// Simulation coordinate time.
    pub t: Vec<f64>,
    /// Centre, simulation coordinates (gauge-dependent).
    pub x: Vec<f64>,
    /// See `x`.
    pub y: Vec<f64>,
    /// See `x`.
    pub z: Vec<f64>,
    /// Christodoulou mass.
    pub mass: Vec<f64>,
    /// Dimensionless spin along z.
    pub chi_z: Vec<f64>,
}

impl Horizon {
    /// Centre at simulation time `t`; NaN outside the track.
    pub fn centre(&self, t: f64) -> [f64; 3] {
        [
            cubic4(&self.t, &self.x, t).0,
            cubic4(&self.t, &self.y, t).0,
            cubic4(&self.t, &self.z, t).0,
        ]
    }
}

/// What the import measured (`tools/sxs/sxs_import.py`), kept with the data.
#[derive(Clone, Debug, PartialEq)]
pub struct Checks {
    /// Energy radiated in the waveform after the reference time, all modes ℓ ≤ 8.
    pub e_rad_waveform: f64,
    /// The same at the comparison resolution.
    pub e_rad_waveform_lower: f64,
    /// The same, only the modes shipped (both signs of m).
    pub e_rad_kept_modes: f64,
    /// Initial ADM energy minus remnant mass.
    pub adm_minus_remnant: f64,
    /// Final spin from Husa et al. 2016, eq. 3.6.
    pub husa_final_spin: f64,
    /// Energy radiated from infinite separation, Husa et al. 2016, eqs. 3.7–3.8 (times the initial mass).
    pub husa_e_rad: f64,
    /// Remnant velocity from the waveform's momentum flux, `−P_rad/M_f`.
    pub kick_from_waveform: [f64; 3],
    /// Kerr (2,2,0) quasi-normal frequency of the remnant, `M ω` (Leaver's method, `qnm` package), `e^{−iωt}`.
    pub qnm_220: [f64; 2],
    /// One-mode ringdown fits of the (2,2) mode from `t_peak + t0` to `t_peak + 70`: `(t0, ω)`.
    pub ringdown_fits: Vec<(f64, [f64; 2])>,
    /// Remnant mass at the comparison resolution.
    pub remnant_mass_lower: f64,
    /// Remnant spin at the comparison resolution.
    pub remnant_chi_lower: f64,
    /// Largest error of the downsampled mode against the catalogue's samples, relative to the mode's peak.
    pub interpolation_error: Vec<(String, f64)>,
}

/// One SXS simulation.
#[derive(Clone, Debug, PartialEq)]
pub struct SxsRun {
    /// e.g. `SXS:BBH:0305`.
    pub id: String,
    /// DOI of its Zenodo record.
    pub doi: String,
    /// Licence of the data.
    pub licence: String,
    /// Attribution to give.
    pub attribution: String,
    /// The catalogue's simulation name.
    pub simulation_name: String,
    /// Resolution used, and the one compared against.
    pub level: String,
    /// See `level`.
    pub comparison_level: String,
    /// End of junk radiation; data start here.
    pub reference_time: f64,
    /// Christodoulou masses at the reference time (sum = 1 = the unit M).
    pub mass1: f64,
    /// See `mass1`.
    pub mass2: f64,
    /// Dimensionless spins along the orbital axis at the reference time.
    pub chi1_z: f64,
    /// See `chi1_z`.
    pub chi2_z: f64,
    /// Orbital eccentricity at the reference time.
    pub eccentricity: f64,
    /// Orbits from the reference time to merger.
    pub orbits: f64,
    /// ADM energy of the initial data.
    pub initial_adm_energy: f64,
    /// Simulation time at which the common horizon appears.
    pub common_horizon_time: f64,
    /// Remnant Christodoulou mass.
    pub remnant_mass: f64,
    /// Remnant dimensionless spin magnitude.
    pub remnant_chi: f64,
    /// Remnant coordinate velocity (the kick).
    pub remnant_velocity: [f64; 3],
    /// Retarded time of the peak of the total strain norm.
    pub t_peak: f64,
    /// Strain modes, m > 0.
    pub modes: Vec<Mode>,
    /// Horizon tracks.
    pub horizons: Vec<Horizon>,
    /// The import's measurements.
    pub checks: Checks,
}

fn num(j: &Json, k: &str) -> Result<f64, String> {
    j.get(k)
        .and_then(Json::num)
        .ok_or(format!("missing number {k}"))
}
fn text(j: &Json, k: &str) -> Result<String, String> {
    j.get(k)
        .and_then(Json::str)
        .map(str::to_string)
        .ok_or(format!("missing string {k}"))
}
fn vec_n<const N: usize>(j: &Json, k: &str) -> Result<[f64; N], String> {
    let a = j
        .get(k)
        .and_then(Json::arr)
        .ok_or(format!("missing array {k}"))?;
    let mut o = [0.0; N];
    for (i, v) in a.iter().take(N).enumerate() {
        o[i] = v.num().ok_or(format!("{k}[{i}]"))?;
    }
    Ok(o)
}

fn read_csv(path: &Path) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let s = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = s.lines();
    let head = lines
        .next()
        .ok_or("empty csv")?
        .split(',')
        .map(str::to_string)
        .collect();
    let rows = lines
        .filter(|l| !l.is_empty())
        .map(|l| l.split(',').map(str::to_string).collect())
        .collect();
    Ok((head, rows))
}

fn f(s: &str) -> Result<f64, String> {
    s.parse::<f64>().map_err(|_| format!("bad number {s:?}"))
}

impl SxsRun {
    /// Load the run `id` (e.g. `"SXS:BBH:0305"`) from `dir`.
    pub fn load(dir: &Path, id: &str) -> Result<SxsRun, String> {
        let stem = id.replace(':', "_");
        let js =
            std::fs::read_to_string(dir.join(format!("{stem}.json"))).map_err(|e| e.to_string())?;
        let j = Json::parse(&js)?;
        let c = j.get("checks").ok_or("missing checks")?;
        let fits = c
            .get("ringdown_fit_t0")
            .and_then(Json::obj)
            .ok_or("missing ringdown fits")?
            .iter()
            .map(|(k, v)| {
                let a = v.arr().ok_or("fit")?;
                Ok((f(k)?, [a[0].num().ok_or("fit")?, a[1].num().ok_or("fit")?]))
            })
            .collect::<Result<Vec<_>, String>>()?;
        let ierr = c
            .get("interpolation_max_error_rel_peak")
            .and_then(Json::obj)
            .ok_or("missing interpolation errors")?
            .iter()
            .map(|(k, v)| (k.clone(), v.num().unwrap_or(f64::NAN)))
            .collect();
        let checks = Checks {
            e_rad_waveform: num(c, "e_rad_waveform_l_le_8")?,
            e_rad_waveform_lower: num(c, "e_rad_waveform_lower_level")?,
            e_rad_kept_modes: num(c, "e_rad_kept_modes")?,
            adm_minus_remnant: num(c, "adm_minus_remnant")?,
            husa_final_spin: num(c, "husa2016_final_spin")?,
            husa_e_rad: num(c, "husa2016_e_rad_from_infinity")?,
            kick_from_waveform: vec_n::<3>(c, "kick_from_waveform")?,
            qnm_220: vec_n::<2>(c, "qnm_220_leaver")?,
            ringdown_fits: fits,
            remnant_mass_lower: num(c, "remnant_mass_lower_level")?,
            remnant_chi_lower: num(c, "remnant_chi_lower_level")?,
            interpolation_error: ierr,
        };
        // Modes.
        let (head, rows) = read_csv(&dir.join(format!("{stem}_modes.csv")))?;
        let cols: Vec<Vec<f64>> = (0..head.len())
            .map(|k| rows.iter().map(|r| f(&r[k])).collect::<Result<Vec<_>, _>>())
            .collect::<Result<_, _>>()?;
        let mut modes = Vec::new();
        for k in (1..head.len()).step_by(2) {
            let lm = head[k].strip_prefix("amp_").ok_or("modes header")?;
            let (l, m) = lm.split_at(1);
            modes.push(Mode {
                l: f(l)? as i32,
                m: f(m)? as i32,
                t: cols[0].clone(),
                amp: cols[k].clone(),
                phase: cols[k + 1].clone(),
            });
        }
        // Horizons.
        let (_, rows) = read_csv(&dir.join(format!("{stem}_horizons.csv")))?;
        let mut horizons: Vec<Horizon> = Vec::new();
        for r in rows {
            if horizons.last().map(|h| h.name != r[0]).unwrap_or(true) {
                horizons.push(Horizon {
                    name: r[0].clone(),
                    t: vec![],
                    x: vec![],
                    y: vec![],
                    z: vec![],
                    mass: vec![],
                    chi_z: vec![],
                });
            }
            let h = horizons.last_mut().unwrap();
            h.t.push(f(&r[1])?);
            h.x.push(f(&r[2])?);
            h.y.push(f(&r[3])?);
            h.z.push(f(&r[4])?);
            h.mass.push(f(&r[5])?);
            h.chi_z.push(f(&r[6])?);
        }
        Ok(SxsRun {
            id: text(&j, "id")?,
            doi: text(&j, "doi")?,
            licence: text(&j, "licence")?,
            attribution: text(&j, "attribution")?,
            simulation_name: text(&j, "simulation_name")?,
            level: text(&j, "level")?,
            comparison_level: text(&j, "comparison_level")?,
            reference_time: num(&j, "reference_time")?,
            mass1: num(&j, "mass1")?,
            mass2: num(&j, "mass2")?,
            chi1_z: num(&j, "chi1_z")?,
            chi2_z: num(&j, "chi2_z")?,
            eccentricity: num(&j, "eccentricity")?,
            orbits: num(&j, "number_of_orbits")?,
            initial_adm_energy: num(&j, "initial_adm_energy")?,
            common_horizon_time: num(&j, "common_horizon_time")?,
            remnant_mass: num(&j, "remnant_mass")?,
            remnant_chi: num(&j, "remnant_chi")?,
            remnant_velocity: vec_n::<3>(&j, "remnant_velocity")?,
            t_peak: num(&j, "t_peak")?,
            modes,
            horizons,
            checks,
        })
    }

    /// Load a run shipped with the crate.
    pub fn shipped(id: &str) -> Result<SxsRun, String> {
        Self::load(&data_dir(), id)
    }

    /// The shipped mode (ℓ, m > 0).
    pub fn mode(&self, l: i32, m: i32) -> Option<&Mode> {
        self.modes.iter().find(|x| x.l == l && x.m == m)
    }

    /// `(Re, Im)` of `r h_lm / M` at retarded time `t`, any sign of m (`h_{l,−m} = (−1)^l h̄_lm`); `None` if the
    /// mode is not shipped.
    pub fn strain(&self, l: i32, m: i32, t: f64) -> Option<[f64; 2]> {
        let md = self.mode(l, m.abs())?;
        let [re, im] = md.at(t);
        Some(if m >= 0 {
            [re, im]
        } else {
            let s = if l % 2 == 0 { 1.0 } else { -1.0 };
            [s * re, -s * im]
        })
    }

    /// Energy radiated in the shipped modes (both signs of m), `(1/16π) Σ ∫ |ḣ_lm|² dt`, from the shipped samples
    /// (three-point Gauss–Legendre on each interval of the cubic).
    pub fn energy_radiated(&self) -> f64 {
        let g = [-0.774_596_669_241_483_4, 0.0, 0.774_596_669_241_483_4];
        let wg = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
        let mut e = 0.0;
        for md in &self.modes {
            let mut s = 0.0;
            for k in 0..md.t.len() - 1 {
                let (a, b) = (md.t[k], md.t[k + 1]);
                let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
                for q in 0..3 {
                    s += wg[q] * h * md.hdot2(c + h * g[q]);
                }
            }
            e += 2.0 * s;
        }
        e / (16.0 * PI)
    }

    /// One damped mode fitted to the (2,2) mode on `[t_peak + t0, t_peak + t1]` at the shipped samples:
    /// least squares of `ln A` and `φ` linear in t, `ω = −φ̇ + i d(ln A)/dt` (so `h ∝ e^{−iωt}`).
    pub fn ringdown_fit(&self, t0: f64, t1: f64) -> [f64; 2] {
        let md = self.mode(2, 2).expect("(2,2) is always shipped");
        let (lo, hi) = (self.t_peak + t0, self.t_peak + t1);
        let pts: Vec<usize> = (0..md.t.len())
            .filter(|&i| md.t[i] >= lo && md.t[i] <= hi)
            .collect();
        let slope = |y: &dyn Fn(usize) -> f64| {
            let n = pts.len() as f64;
            let mt = pts.iter().map(|&i| md.t[i]).sum::<f64>() / n;
            let my = pts.iter().map(|&i| y(i)).sum::<f64>() / n;
            let num: f64 = pts.iter().map(|&i| (md.t[i] - mt) * (y(i) - my)).sum();
            let den: f64 = pts.iter().map(|&i| (md.t[i] - mt) * (md.t[i] - mt)).sum();
            num / den
        };
        let dlna = slope(&|i| libm::log(md.amp[i]));
        let dphi = slope(&|i| md.phase[i]);
        [-dphi, dlna]
    }
}

/// Husa et al. 2016 (arXiv:1508.07250) fits for aligned spins: final spin (eq. 3.6) and the energy radiated from
/// infinite separation over the initial mass (eqs. 3.7–3.8). Stated RMS errors 6.8e-3 and 4e-4.
pub fn husa_2016(m1: f64, m2: f64, chi1: f64, chi2: f64) -> (f64, f64) {
    let mt = m1 + m2;
    let eta = m1 * m2 / (mt * mt);
    let s = (m1 * m1 * chi1 + m2 * m2 * chi2) / (mt * mt);
    let (e2, e3, e4) = (eta * eta, eta * eta * eta, eta * eta * eta * eta);
    let a = s + 2.0 * libm::sqrt(3.0) * eta - 4.399 * e2 + 9.397 * e3 - 13.181 * e4
        + (-0.085 * s + 0.102 * s * s - 1.355 * s * s * s - 0.868 * s * s * s * s) * eta
        + (-5.837 * s - 2.097 * s * s + 4.109 * s * s * s + 2.064 * s * s * s * s) * e2;
    let sh = s / (1.0 - 2.0 * eta);
    let ens = 0.0559745 * eta + 0.580951 * e2 - 0.960673 * e3 + 3.35241 * e4;
    let erad = ens * (1.0 + sh * (-0.00303023 - 2.00661 * eta + 7.70506 * e2))
        / (1.0 + sh * (-0.67144 - 1.47569 * eta + 7.30468 * e2));
    (a, erad)
}

impl Method for SxsRun {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "sxs",
            name: "SXS numerical-relativity simulation (data)",
            kind: Kind::Data,
            model: "SpEC binary black hole: extrapolated (N = 2) strain modes r h_lm/M against retarded time; horizon tracks in simulation coordinates (gauge-dependent)",
            evaluation: Evaluation::Table,
            domain: "reference time ≤ t ≤ t_peak + 120 M; the shipped modes only; this one simulation (no interpolation between simulations)",
            error: "numerical resolution, estimated by the comparison level; downsampling error per mode in the checks",
            reference: "SXS Collaboration catalogue, Boyle et al. 2019, CQG 36 195006; cite each run by its DOI (source)",
            params: vec![
                ("mass1", self.mass1),
                ("mass2", self.mass2),
                ("chi1_z", self.chi1_z),
                ("chi2_z", self.chi2_z),
                ("remnant_mass", self.remnant_mass),
                ("remnant_chi", self.remnant_chi),
                ("t_peak", self.t_peak),
            ],
            source: Some(Source {
                dataset: self.id.clone(),
                doi: self.doi.clone(),
                licence: self.licence.clone(),
                attribution: self.attribution.clone(),
            }),
        }
    }
}
