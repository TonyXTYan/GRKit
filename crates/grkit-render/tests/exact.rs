//! The error bounds the README states, as tests: the sweep table against the closed forms (a star, and a hole
//! with its logarithmic edge), and the Node renderers' RK4 rows against the closed forms.

use grkit_render::check::{run, Case};
use grkit_render::exact::{EdgeKind, Exact, SweepTable};
use grkit_render::optics::{Index, Model};
use std::f64::consts::PI;

fn table(model: Model, m: f64, d: f64, radius: f64, n: usize) -> (SweepTable, f64) {
    let t = SweepTable::new(Exact::new(Index::new(model, m), d, radius), PI, n);
    let e = t.max_error(5, 1e-6);
    (t, e)
}

#[test]
fn sweep_table_meets_its_bound_for_a_star() {
    for model in [Model::Gr, Model::Patch] {
        let (t, e) = table(model, 1.0, 42.72, 10.0, 1024);
        assert_eq!(t.edge().1, EdgeKind::Surface);
        assert!(e < 1e-9, "{model:?} star: {e:e}");
        // halving the spacing cuts the error by about 2⁴ (cubic interpolation), so the bound is honest
        let (_, e2) = table(model, 1.0, 42.72, 10.0, 2048);
        assert!(e2 < e / 6.0, "{model:?}: {e:e} → {e2:e}");
    }
}

#[test]
fn sweep_table_meets_its_bound_near_a_photon_sphere() {
    // GR hole: isotropic surface inside the photon sphere, so the edge is the critical ray and the sweep
    // diverges like −ln(θ − θ_c); the log-stretched table (4096 intervals) follows it to 10⁻⁹ rad down to θ − θ_c = 10⁻⁶, and
    // below that tracks the closed form to within the closed form's own f64 conditioning, θ ε / (θ − θ_c)
    let (_, e1) = table(Model::Gr, 1.0, 20.0, 0.6, 1024);
    let (t, e) = table(Model::Gr, 1.0, 20.0, 0.6, 4096);
    assert!(e < e1 / 50.0, "hole convergence: {e1:e} → {e:e}");
    assert_eq!(t.edge().1, EdgeKind::PhotonSphere);
    assert!(e < 1e-9, "hole: {e:e}");
    let (edge, _) = t.edge();
    let ex = Exact::new(Index::new(Model::Gr, 1.0), 20.0, 0.6);
    for k in [1e-7, 1e-9, 1e-11] {
        let th = edge + k;
        let (a, b) = (t.eval(th).unwrap(), ex.sweep(th).unwrap());
        let cond = th * f64::EPSILON / k;
        assert!((a - b).abs() < 1e-9 + 1e3 * cond, "θ−θc {k:e}: {a} vs {b}");
    }
    assert!(t.eval(edge - 1e-9).is_none());
}

#[test]
fn rk4_rows_agree_with_the_closed_forms() {
    for model in [Model::Gr, Model::Patch] {
        let c = Case {
            name: "fan",
            ix: Index::new(model, 1.0),
            d: 42.720018726587654,
            radius: 10.0,
            step: 0.1,
            far: 140.0,
            frac: 0.05,
            thmax: 1.45,
        };
        let r = run(&c, 24);
        assert!(r.edge_err.abs() < 1e-7, "{model:?} edge {:e}", r.edge_err);
        assert!(r.far_max < 1e-7, "{model:?} far {:e}", r.far_max);
        assert!(
            r.node_theta_max < 1e-10,
            "{model:?} node angle {:e}",
            r.node_theta_max
        );
        assert!(
            r.node_time_max < 1e-4,
            "{model:?} node time {:e}",
            r.node_time_max
        );
        assert!(r.nodes > 10_000);
    }
}

#[test]
fn edge_and_sweep_table_inside_photon_sphere() {
    let m: f64 = 1.0;
    let r_o: f64 = 2.5;
    let rho_o = (r_o.sqrt() + (r_o - 2.0 * m).sqrt()).powi(2) * 0.25;
    let ex = Exact::new(Index::new(Model::Gr, m), rho_o, 0.5 * m);
    let (edge, kind) = ex.edge();
    let want = PI - (3.0 * 3.0f64.sqrt() * m * (1.0 - 2.0 * m / r_o).sqrt() / r_o).asin();
    assert_eq!(kind, EdgeKind::PhotonSphere);
    assert!(
        edge > 0.5 * PI && (edge - want).abs() < 1e-14,
        "{edge} vs {want}"
    );
    // the rays outside that edge escape, and the table holds their sweeps: none at all straight out
    let tab = SweepTable::new(ex, PI, 4096);
    assert_eq!(tab.edge(), (edge, EdgeKind::PhotonSphere));
    assert!(ex.sweep(edge - 1e-9).is_none() && ex.sweep(edge + 1e-9).is_some());
    assert!(ex.sweep(PI).unwrap().abs() < 1e-14);
    for k in 1..50 {
        let theta = edge + (PI - edge) * k as f64 / 50.0;
        let (got, want) = (tab.eval(theta).unwrap(), ex.sweep(theta).unwrap());
        assert!((got - want).abs() < 1e-8, "{theta}: {got} vs {want}");
    }
    // At or inside horizon/surface: NaN edge and clean SweepTable termination
    let inside = Exact::new(Index::new(Model::Gr, m), 0.5 * m, 0.5 * m);
    assert!(inside.edge().0.is_nan());
    let _ = SweepTable::new(inside, PI, 16);
    let inside_patch = Exact::new(Index::new(Model::Patch, m), 5.0, 10.0);
    assert!(inside_patch.edge().0.is_nan());
}
