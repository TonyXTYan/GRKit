//! The first-person demo's lens stars seen from many viewpoints and in many directions, exactly (GR) and through
//! the patch's own index solved exactly, for `tools/demo_lens/compare.py` to set against the demo's JS.
//!
//! Units are the demo's metres with `c = 1` and `m = r_g`. The demo's distances are the patch's radius, which is the
//! isotropic radius of the same spacetime (docs/lensing-vs-patch.md), and a static observer's viewing angles are
//! isotropic coordinate angles, so a demo eye `D` metres from the star is a static observer at isotropic `ρ = D`.
//!
//! Writes, under the directory given (default `docs/demo-lensing`):
//! - `exact_sky.csv`: set, D, θ (deg, from the star's direction), the bend seen in GR and in the patch (rad; NaN
//!   where the ray traced back ends on the star or in the hole).
//! - `exact_near.csv`: set, D, ρ_s, Δφ (deg), the apparent angle of a static point source from the star's direction
//!   in GR and in the patch (rad), for the near field (a laser's glow, a ship behind the star).
//! - `exact_ring.csv`: set, D, Einstein ring (GR, patch) and dark-disc edge (GR, patch), rad.

use core::f64::consts::PI;
use grkit_match::{dark_disc, einstein_ring, gr_view, seen_bend, Patch, Seen};
use grkit_schwarzschild::Schwarzschild;
use std::fmt::Write as _;
use std::fs;

/// The demo's three stars (src/lens.js LENS_SETS): name, r_g (m), patch radius R (m).
const SETS: [(&str, f64, f64); 3] = [("A", 0.25, 6.0), ("B", 1.0, 10.0), ("C", 3.0, 8.0)];

/// Viewpoints: just outside the star, two radii out, the scenes' 40 m, and further.
fn viewpoints(radius: f64) -> [f64; 6] {
    [1.25 * radius, 2.0 * radius, 40.0, 160.0, 1000.0, 10000.0]
}

fn patch_bend(seen: Seen, theta: f64) -> f64 {
    seen_bend(seen, theta)
}

/// The apparent angle from the star's direction of a static source at `(ρ_e, Δφ)`, seen from `ρ_o`, primary
/// image, in the patch: `sin θ = b / (ρ_o + 2m)`, on the near side of 90° when the light arrives moving outwards.
/// NaN when the ray turns inside the body (patch radius `radius`): the source is hidden.
fn patch_seen(p: &Patch, m: f64, radius: f64, rho_e: f64, rho_o: f64, dphi: f64) -> f64 {
    let (b, _) = p.image(rho_e, rho_o, dphi);
    let near = rho_e.min(rho_o);
    let far = rho_e.max(rho_o);
    let edge = p.impact_parameter(near, 1.0);
    let monotone = dphi <= p.sweep_from_turning(edge, far);
    if !monotone && b - 2.0 * m <= radius {
        return f64::NAN;
    }
    let outward = if monotone { rho_e < rho_o } else { true };
    let s = (b / (rho_o + 2.0 * m)).min(1.0);
    if outward {
        libm::asin(s)
    } else {
        PI - libm::asin(s)
    }
}

fn main() {
    let dir = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "docs/demo-lensing".into());
    fs::create_dir_all(&dir).unwrap();

    let mut sky = String::from("set,D,theta_deg,gr_bend,patch_bend\n");
    let mut near = String::from("set,D,rho_s,dphi_deg,gr_theta,patch_theta\n");
    let mut ring = String::from("set,D,gr_ring,patch_ring,gr_disc,patch_disc\n");
    for (name, m, radius) in SETS {
        let s = Schwarzschild::new(m);
        let p = Patch::new(m);
        let surface = s.areal_radius(radius);
        for d in viewpoints(radius) {
            let r_o = s.areal_radius(d);
            for k in 1..360 {
                let theta_deg = 0.5 * k as f64;
                let theta = theta_deg.to_radians();
                let gr = seen_bend(gr_view(&s, r_o, theta, surface), theta);
                let pb = patch_bend(p.view(d, theta, radius), theta);
                writeln!(sky, "{name},{d},{theta_deg},{gr:.17e},{pb:.17e}").unwrap();
            }
            let (gr_ring, patch_ring, _) = einstein_ring(m, d);
            let (gr_disc, patch_disc) = dark_disc(m, d, surface);
            writeln!(
                ring,
                "{name},{d},{gr_ring:.17e},{patch_ring:.17e},{gr_disc:.17e},{patch_disc:.17e}"
            )
            .unwrap();
            for rho_s in [1.5 * radius, 3.0 * radius, 40.0] {
                for dphi_deg in [60.0, 120.0, 150.0, 165.0, 175.0] {
                    let dphi = f64::to_radians(dphi_deg);
                    let im = s.image(s.areal_radius(rho_s), r_o, dphi, 0);
                    // a ray whose periapsis is under the surface is blocked: the source is hidden
                    let blocked = im.periapsis.is_finite() && im.periapsis < surface;
                    let gr = if blocked {
                        f64::NAN
                    } else {
                        libm::atan2(im.sin_obs, im.cos_obs)
                    };
                    let pt = patch_seen(&p, m, radius, rho_s, d, dphi);
                    writeln!(near, "{name},{d},{rho_s},{dphi_deg},{gr:.17e},{pt:.17e}").unwrap();
                }
            }
        }
    }
    fs::write(format!("{dir}/exact_sky.csv"), sky).unwrap();
    fs::write(format!("{dir}/exact_near.csv"), near).unwrap();
    fs::write(format!("{dir}/exact_ring.csv"), ring).unwrap();
    println!("wrote {dir}/exact_sky.csv, exact_near.csv, exact_ring.csv");
}
