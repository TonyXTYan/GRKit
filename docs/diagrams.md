# Chart maps for Penrose and Kruskal diagrams

Date: 30 Dec 2026. Crate: `grkit-bridges`, module `diagrams`. G = c = 1.

Issue 35 asks for an education lab of Penrose–Carter and Kruskal–Szekeres diagrams. This note is the backend those pictures will call. There is no lab yet: no page, no `kit.json` entry.

**In short.** A Penrose diagram here is the conformal compactification of a double-null chart. Radial light is at 45°. Maximal extensions, white holes, inner-horizon crossings and Ellis's wormhole are exact or prescribed geometries and idealised or speculative; collapse has no white hole and no second exterior.

## What a lab will ask for

| Chart | Function | What it returns |
|---|---|---|
| Minkowski (t, r) → Penrose | `minkowski_penrose` | (T′, R′) of the diamond, r ≥ 0 |
| Schwarzschild r* | `tortoise_schwarzschild` | r + 2M ln\|r/2M − 1\| |
| Schwarzschild (t, r) → Kruskal (U, V) | `schwarzschild_to_uv` | every region; agrees with `Kruskal::from_static` in region I |
| Kruskal (U, V) → (t, r, region) | `kruskal_to_schwarzschild` | t = ±∞ on a horizon |
| Kruskal (T, X) | `uv_to_tx`, `schwarzschild_to_tx` | T = ½(V+U), X = ½(V−U) |
| Kruskal → Penrose | `kruskal_penrose`, `schwarzschild_penrose` | arctan of U and of V; the second stays finite when (U, V) overflow |
| Constant r, constant t, r = 0 | `kruskal_const_r`, `kruskal_const_t_region_i`, `schwarzschild_singularity_tx` | hyperbolae, and UV = 1 |
| Reissner–Nordström | `tortoise_rn`, `rn_penrose_patch`, `rn_region`, `rn_kruskal_outer` | sub-, extremal and super-extremal |
| Kerr–Newman, axis | `tortoise_kn_axis`, `kn_axis_penrose` | dr*/dr = (r² + a²)/Δ; r may be negative; the ring is off this slice |
| Kottler | `kottler_horizons`, `tortoise_kottler`, `kottler_scri` | de Sitter and anti-de Sitter; ℐ spacelike, null or timelike |
| Pure de Sitter | `desitter_penrose` | static patch |
| Ellis | `ellis_penrose` | speculative; labelled so |
| Collapse | `collapse_surface`, `infall_proper_time`, `hover_proper_time` | Oppenheimer–Snyder surface; τ finite at r = 2M |

The compactification is U′ = arctan U, V′ = arctan V, T′ = ½(V′+U′), R′ = ½(V′−U′). For a number that overflows, `atan_from_ln` uses the logarithm of its absolute value.

The inverse Kruskal time uses log|V| − log|U|, so it stays finite whenever U and V themselves are finite. A patch compactified from (t, r*) keeps t as the diagram time only where t is timelike. Where r is timelike, the patch is turned so that the future points to increasing T′: decreasing r in a black-hole interior, increasing r in a white-hole interior, and increasing r outside a cosmological horizon. The white-hole flag does not reverse t, because that would send the future downward where t is timelike. The tortoise returns −∞ at an event horizon and +∞ at an inner or cosmological horizon, which are the limits of the closed forms. At the Nariai double horizon the two sides diverge to opposite infinities, so the endpoint itself is undefined. For tiny Λ the Kottler tortoise keeps the Schwarzschild difference by forming the large-root logarithms with log1p.

## Labels

- Maximal Schwarzschild, maximal Reissner–Nordström and the Kerr axis extension are exact solutions and **idealised extensions**. A hole made by collapse has the star's interior where regions III and IV would be.
- `collapse_surface` is Oppenheimer and Snyder's dust, the second half of the cycloid already in `kruskal`. The interior is homogeneous dust. Nothing here follows a real star.
- Inner-horizon crossings of Reissner–Nordström stay subject to the blueshift of `docs/bridges.md`.
- Ellis's diagram is **speculative**: the throat needs matter that breaks the null-energy condition.

## What is still the lab

Linked views, dragging an event, launching a worldline from a click, sliders, presets, drawing, accessibility, and the WebAssembly bindings in `grkit-web`. The maps here are pointwise; the lab samples the curves.

## Checks

`cargo test -p grkit-bridges --release --test diagrams` and `python3 oracle/cas/run.py DIA`.
