//! The method behind each render, as a `grkit-methods` tag, written into the meta files under `"method"` so a
//! viewer can show whether a picture is exact general relativity or an approximation.

use crate::optics::Model;
use crate::table::Far;
use grkit_methods::lens::SrPatch;
use grkit_methods::{Evaluation, Kind, Method, MethodInfo};

/// Tolerance quoted for the patch's domain in the render metadata.
pub const PATCH_TOL: f64 = 0.01;

/// The lens model of the `fan`, `orbit` and `sling` renders: exact Schwarzschild (`gr`) or SRKit's gravity patch.
pub fn lens(model: Model, far: Far) -> MethodInfo {
    match model {
        Model::Gr => MethodInfo {
            id: "schwarzschild-isotropic-fermat",
            name: "Schwarzschild, exact (Fermat rays in isotropic coordinates)",
            kind: Kind::Exact,
            model: "Schwarzschild; light's spatial paths are Fermat rays of n = (1 + h)³/(1 − h), h = m/2ρ",
            evaluation: match far {
                Far::Rk4 => Evaluation::Integration,
                Far::Exact => Evaluation::ClosedForm,
                Far::Pixel => Evaluation::Table,
            },
            domain: "outside the body or horizon",
            error: match far {
                Far::Rk4 => "RK4 as the Node renderers, residual bend beyond σ = 1e6 under 1e-6 rad",
                Far::Exact => "far directions from the closed-form sweep at each row, interpolated between rows",
                Far::Pixel => "closed-form sweep per pixel through a 4096-interval table",
            },
            reference: "grkit-render optics (port of the first-person demo's exactlens.js); grkit-schwarzschild",
            params: vec![("m", 1.0)],
            source: None,
        },
        Model::Patch => {
            let mut info = SrPatch {
                m: 1.0,
                tol: PATCH_TOL,
            }
            .info();
            info.evaluation = match far {
                Far::Rk4 => Evaluation::Integration,
                Far::Exact => Evaluation::ClosedForm,
                Far::Pixel => Evaluation::Table,
            };
            info
        }
    }
}

/// The Kerr camera (`kerr`): exact Kerr rays by Mino-time closed forms.
pub fn kerr_camera(a: f64) -> MethodInfo {
    MethodInfo {
        id: "kerr-camera",
        name: "Kerr, exact null geodesics (Mino-time closed forms)",
        kind: Kind::Exact,
        model: "Kerr, Boyer-Lindquist; camera static or boosted, thin Keplerian disc when shaded",
        evaluation: Evaluation::Quadrature,
        domain: "camera outside the horizon; images up to --max-order",
        error: "elliptic closed forms and batched quadrature; see grkit-render's README for the measured accuracy",
        reference: "Carter 1968 (separated equations); grkit-render kerr::ray (Mino-time closed forms)",
        params: vec![("m", 1.0), ("a", a)],
        source: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gr_is_exact_and_the_patch_is_not() {
        for far in [Far::Rk4, Far::Exact, Far::Pixel] {
            assert_eq!(lens(Model::Gr, far).kind, Kind::Exact);
            let p = lens(Model::Patch, far);
            assert_eq!(p.kind, Kind::Approximate);
            assert!(p.name.contains("not general relativity"));
        }
        assert_eq!(
            lens(Model::Gr, Far::Rk4).evaluation,
            Evaluation::Integration
        );
        assert_eq!(kerr_camera(0.9).kind, Kind::Exact);
    }
}
