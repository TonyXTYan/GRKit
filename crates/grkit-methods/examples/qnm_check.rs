//! Leaver solver against the qnm package's table (oracle/qnm_reference.csv).
//! `cargo run --release -p grkit-methods --example qnm_check`
use grkit_methods::qnm::KerrQnm;
fn main() {
    let csv = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../oracle/qnm_reference.csv"
    ))
    .unwrap();
    let mut worst: f64 = 0.0;
    for line in csv
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('l'))
    {
        let v: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let (l, m, n, a) = (v[0] as i32, v[1] as i32, v[2] as usize, v[3]);
        let t = std::time::Instant::now();
        let q = KerrQnm { l, m, n }.at(a);
        let dt = t.elapsed().as_secs_f64();
        match q {
            Some(q) => {
                let e = (q.omega[0] - v[4]).hypot(q.omega[1] - v[5]) / v[4].hypot(v[5]);
                let ea = (q.sep[0] - v[6]).hypot(q.sep[1] - v[7]) / v[6].hypot(v[7]).max(1.0);
                worst = worst.max(e);
                println!("({l},{m},{n}) a {a}: {:.12} {:+.12}i  ref {:.12} {:+.12}i  rel {e:.1e}  A rel {ea:.1e}  depth {:.1e}  {dt:.2}s", q.omega[0], q.omega[1], v[4], v[5], q.depth_change);
            }
            None => println!("({l},{m},{n}) a {a}: FAILED"),
        }
    }
    println!("worst {worst:.2e}");
}
