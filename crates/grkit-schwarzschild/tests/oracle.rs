//! GRKit against the independent 40-digit table in `oracle/oracle.csv` (written by `oracle/oracle_check.py`
//! with mpmath quadrature straight from the geodesic equations, and checked there against Darwin's closed
//! form). `m = 1`, times as `c·t`.

use grkit_schwarzschild::{Fate, Schwarzschild};

const TABLE: &str = include_str!("../../../oracle/oracle.csv");

fn num(s: &str) -> f64 {
    s.parse().unwrap_or_else(|_| panic!("not a number: {s}"))
}

#[test]
fn oracle_table() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    let mut rows = 0;
    for line in TABLE.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        let (id, label, value) = (f[0], f[2], num(f[6]));
        // tolerance: relative, widened only near b_c, where α' ~ 1/(b − b_c) magnifies the rounding of b itself
        let (got, tol) = match f[1] {
            "deflection" => {
                if label.starts_with("b=b_c(1+") {
                    let e = num(&label["b=b_c(1+".len()..label.len() - 1]);
                    (s.deflection(bc * (1.0 + e)), 4e-16 / e)
                } else {
                    (s.deflection(num(f[3])), 2e-15)
                }
            }
            "sweep_from_periapsis" => (s.sweep_from_periapsis(num(f[3]), num(f[4])), 2e-15),
            "time_from_periapsis" => (s.time_from_periapsis(num(f[3]), num(f[4])), 2e-15),
            "sweep_between" => (s.sweep_between(num(f[3]), num(f[4]), num(f[5])), 2e-15),
            "time_between" => (s.time_between(num(f[3]), num(f[4]), num(f[5])), 2e-15),
            "image_b" => {
                let (dphi, order) = f[5].split_once(':').unwrap();
                (
                    s.image(num(f[3]), num(f[4]), num(dphi), order.parse().unwrap())
                        .b,
                    1e-14,
                )
            }
            "launch_sweep_out" | "launch_sweep_in" | "launch_time_out" | "launch_time_in" => {
                let (r0, sin_psi, end) = (num(f[3]), num(f[4]), num(f[5]));
                let cos_psi = (1.0 - sin_psi * sin_psi).sqrt();
                let cos_psi = if f[1].ends_with("out") {
                    cos_psi
                } else {
                    -cos_psi
                };
                let (sweep, time) = match s.launch(r0, sin_psi, cos_psi, end) {
                    Fate::Escapes { sweep, .. } => (sweep, f64::NAN),
                    Fate::Absorbed { sweep, time, .. } => (sweep, time),
                };
                // the sweep goes as −ln|1 − b/b_c|, so the rounding of b is felt 1/|1 − b/b_c| times over
                let gap = (1.0 - s.impact_parameter(r0, sin_psi) / bc).abs();
                let got = if f[1].contains("sweep") { sweep } else { time };
                (got, 4e-15 + 2e-16 / gap)
            }
            q => panic!("unknown quantity {q}"),
        };
        let err = if value == 0.0 {
            got.abs()
        } else {
            (got - value).abs() / value.abs()
        };
        assert!(
            err <= tol,
            "{id} {label}: got {got:e}, oracle {value:e}, relative error {err:e} > {tol:e}"
        );
        rows += 1;
    }
    assert_eq!(rows, 63);
}
