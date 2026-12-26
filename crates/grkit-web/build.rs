//! Packs the (2, 2) modes of the two SXS runs that `grkit-methods` ships for the merger lab: time, amplitude and phase as `f32`, a tenth
//! of the size of the tables. The tables stay where they are, with their licence (CC BY 4.0) and credit. And the coastlines for the wave lab, as `i16`.

use std::path::Path;
use std::{env, fs};

fn main() {
    let from = Path::new("../grkit-methods/data/sxs");
    let to = env::var("OUT_DIR").expect("cargo sets it");
    for run in ["0180", "0305"] {
        let file = from.join(format!("SXS_BBH_{run}_modes.csv"));
        println!("cargo:rerun-if-changed={}", file.display());
        let text = fs::read_to_string(&file).expect("the shipped run");
        assert!(text.starts_with("t,amp_22,phase_22,"));
        let rows: Vec<[f64; 3]> = text
            .lines()
            .skip(1)
            .map(|l| {
                let mut cells = l
                    .split(',')
                    .map(|c| c.parse::<f64>().expect("numbers only"));
                core::array::from_fn(|_| cells.next().expect("three columns"))
            })
            .collect();
        // single precision holds times and angles better from the peak than from the beginning
        let peak = rows
            .iter()
            .fold(rows[0], |a, r| if r[1] > a[1] { *r } else { a });
        let bytes: Vec<u8> = rows
            .iter()
            // twelve rounds before the peak, two turns of the phase to each
            .filter(|r| r[2] - peak[2] < 12.0 * 4.0 * std::f64::consts::PI)
            .flat_map(|r| [r[0] - peak[0], r[1], peak[2] - r[2]])
            .flat_map(|v| (v as f32).to_le_bytes())
            .collect();
        fs::write(Path::new(&to).join(format!("sxs_{run}.bin")), bytes).expect("written");
    }
    // each ring: how many points, then longitude and latitude in hundredths of a degree
    println!("cargo:rerun-if-changed=data/land.txt");
    let mut land: Vec<u8> = vec![];
    for line in fs::read_to_string("data/land.txt")
        .expect("the coastlines")
        .lines()
    {
        let cells: Vec<i16> = line
            .split(' ')
            .map(|c| c.parse().expect("whole numbers"))
            .collect();
        land.extend(((cells.len() / 2) as i16).to_le_bytes());
        land.extend(cells.iter().flat_map(|v| v.to_le_bytes()));
    }
    fs::write(Path::new(&to).join("land.bin"), land).expect("written");
}
