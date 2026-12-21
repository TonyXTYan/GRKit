//! TaylorT4 matched to an SXS run's (2,2) phase over a window early in the inspiral, then compared later.
//!
//! Matching: the GW phase of the (2,2) mode, `ψ(t) = −arg h₂₂`, against `2Φ_PN(t − τ) + δ`; δ is the mean
//! difference over the window and τ minimises its variance (golden-section search). The SXS phase includes the
//! small non-orbital part of ψ (tail terms, ≈ log corrections), so ψ ≠ 2Φ exactly; inferred to be below the
//! differences reported.

use crate::pn::{Inspiral, TaylorT4};
use crate::sxs::{cubic4, SxsRun};

/// Result of matching.
#[derive(Clone, Debug)]
pub struct Matched {
    /// Time shift τ (PN time = SXS time − τ).
    pub tau: f64,
    /// Phase offset δ.
    pub delta: f64,
    /// The PN inspiral.
    pub pn: Inspiral,
    /// RMS of ψ_SXS − (2Φ + δ) over the window.
    pub window_rms: f64,
}

/// SXS GW phase ψ = −arg h₂₂ and frequency ω₂₂ = ψ̇ at t.
pub fn sxs_psi(run: &SxsRun, t: f64) -> (f64, f64) {
    let m = run.mode(2, 2).unwrap();
    let (p, dp) = cubic4(&m.t, &m.phase, t);
    (-p, -dp)
}

fn pn_phi(pn: &Inspiral, t: f64) -> f64 {
    cubic4(&pn.t, &pn.phi, t).0
}

/// Match `model` to `run` over `[t0, t1]` (SXS retarded time).
pub fn match_to_sxs(model: &TaylorT4, run: &SxsRun, t0: f64, t1: f64) -> Matched {
    let (_, w0) = sxs_psi(run, t0);
    // Start the PN orbit a little below the window's frequency and run it to the ISCO.
    let x0 = (0.45 * w0).powf(2.0 / 3.0);
    let pn = model.evolve(0.0, x0, 0.0, 1.0 / 6.0, 1e7);
    let n = 400;
    let ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect();
    let psis: Vec<f64> = ts.iter().map(|&t| sxs_psi(run, t).0).collect();
    let cost = |tau: f64| {
        let d: Vec<f64> = ts
            .iter()
            .zip(&psis)
            .map(|(&t, &p)| p - 2.0 * pn_phi(&pn, t - tau))
            .collect();
        let mean = d.iter().sum::<f64>() / d.len() as f64;
        let var = d.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / d.len() as f64;
        (var, mean)
    };
    // τ such that the PN frequency at t0 − τ equals ω(t0): bracket the search around it.
    let mut k = 0;
    while k + 1 < pn.x.len() && 2.0 * pn.x[k].powf(1.5) < w0 {
        k += 1;
    }
    let guess = t0 - pn.t[k];
    let (mut a, mut b) = (guess - 300.0, guess + 300.0);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    for _ in 0..80 {
        if cost(c).0 < cost(d).0 {
            b = d;
        } else {
            a = c;
        }
        c = b - g * (b - a);
        d = a + g * (b - a);
    }
    let tau = 0.5 * (a + b);
    let (var, delta) = cost(tau);
    Matched {
        tau,
        delta,
        pn,
        window_rms: var.sqrt(),
    }
}

impl Matched {
    /// ψ_SXS(t) − ψ_PN(t) after matching; NaN past the end of the PN orbit.
    pub fn dephasing(&self, run: &SxsRun, t: f64) -> f64 {
        sxs_psi(run, t).0 - 2.0 * pn_phi(&self.pn, t - self.tau) - self.delta
    }
    /// The SXS time at which the PN orbit reaches its end (x = 1/6).
    pub fn t_end(&self) -> f64 {
        self.pn.t.last().unwrap() + self.tau
    }
}
