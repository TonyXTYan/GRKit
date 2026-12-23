#![allow(dead_code)]
//! Shared test helpers: the oracle table and a few integration utilities.

use grkit_metric::geodesic::trace;
use grkit_metric::metric::{geodesic_rhs, Metric};
use grkit_metric::ode::Options;

pub const ORACLE: &str = include_str!("../../oracle/oracle.csv");

/// (params, value) of oracle row `id`.
pub fn oracle(id: &str) -> (Vec<(String, f64)>, f64) {
    for line in ORACLE.lines() {
        if line.starts_with('#') || line.starts_with("id,") {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f[0] == id {
            let params = f[3]
                .split(';')
                .map(|kv| {
                    let mut it = kv.split('=');
                    (
                        it.next().unwrap().to_string(),
                        it.next().unwrap().parse::<f64>().unwrap(),
                    )
                })
                .collect();
            return (params, f[4].parse().unwrap());
        }
    }
    panic!("no oracle row {id}");
}

pub fn param(p: &[(String, f64)], k: &str) -> f64 {
    p.iter()
        .find(|(n, _)| n == k)
        .unwrap_or_else(|| panic!("no param {k}"))
        .1
}

/// All rows whose id starts with `prefix`.
pub fn oracle_ids(prefix: &str) -> Vec<String> {
    ORACLE
        .lines()
        .filter(|l| l.starts_with(prefix))
        .map(|l| l.split(',').next().unwrap().to_string())
        .collect()
}

pub fn tight() -> Options {
    Options {
        rtol: 1e-13,
        atol: 1e-15,
        ..Options::default()
    }
}

/// Integrate the geodesic from y0 to exactly affine parameter `lam`.
pub fn state_at<M: Metric>(m: &M, y0: [f64; 8], lam: f64, opts: Options) -> [f64; 8] {
    trace(m, y0, lam, opts, |_| None, None).y
}

/// Affine parameter at which component `idx` of the state reaches `value`,
/// by Newton's method on whole re-integrations from y0 (each run lands
/// exactly on its end parameter), starting from `guess`.
pub fn hit<M: Metric>(
    m: &M,
    y0: [f64; 8],
    idx: usize,
    value: f64,
    guess: f64,
    opts: Options,
) -> (f64, [f64; 8]) {
    let mut lam = guess;
    let mut y = state_at(m, y0, lam, opts);
    for _ in 0..8 {
        let dy = geodesic_rhs(m, &y);
        let step = (y[idx] - value) / dy[idx];
        lam -= step;
        y = state_at(m, y0, lam, opts);
        if step.abs() < 1e-14 * lam.abs().max(1.0) {
            break;
        }
    }
    (lam, y)
}

pub fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}
