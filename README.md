# GRKit

GRKit works out how light and matter move in curved spacetime: round still and spinning black holes, past a moving observer, and in the gravitational waves of a merger. It also models wormholes, white holes and warp bubbles, and says which results are exact, approximate or speculative.

It is the general-relativity sibling of [SRKit](https://github.com/TonyXTYan/SRKit). SRKit stays flat; its gravity (`srkit-gravity`) is a gravity patch to special relativity, not general relativity.

Status (23 Dec 2026): public, early. Work goes on `claude/dev` and reaches `main` when it has been checked and approved. Site with renders: [tonyxtyan.github.io/GRKit](https://tonyxtyan.github.io/GRKit/) (from `site/` and `labs/`, deployed by `.github/workflows/pages.yml` on pushes to `main`). Physics numbers are backed by tests and oracles; timings in the crate READMEs are indicative only.

## Crates

| crate | what it is |
|---|---|
| `grkit-num` | Carlson `R_F`, Legendre `K` and `F`, adaptive Gauss–Kronrod, root finding without derivatives (Chandrupatla) and bisection; `no_std`, pure-Rust `libm` |
| `grkit-schwarzschild` | exact Schwarzschild light rays: deflection, capture, travel time, images, launches from a static observer |
| `grkit-match` | SRKit's gravity patch for light measured against the exact rays ([docs/lensing-vs-patch.md](docs/lensing-vs-patch.md), [docs/demo-lensing/tables.md](docs/demo-lensing/tables.md)) |
| [`grkit-metric`](crates/grkit-metric/README.md) | metrics, curvature and geodesics: Kerr, Kerr–Newman, Reissner–Nordström, Kottler, Ellis wormhole; in `f64` or, with `grkit-prec`, at 128 to 1024 bits; holes and points known to an error bar, with correlations kept, and the sign conventions of other texts ([docs/measured.md](docs/measured.md)) |
| [`grkit-bridges`](crates/grkit-bridges/README.md) | white-hole outflow, the bounce inside a charged hole and its blueshift, wormholes with the matter they need, and the chart maps for Penrose and Kruskal diagrams; each model labelled an idealised extension or speculative, and none a claim about real black holes ([docs/bridges.md](docs/bridges.md), [docs/diagrams.md](docs/diagrams.md)) |
| `grkit-arrival` | prototype: certified Schwarzschild arrival decisions on SRKit's integer clocks |
| [`grkit-prec`](crates/grkit-prec/README.md) | number types behind one `Scalar` trait (fast and certified), benchmarked; closed-form Kerr orbits, metrics and curvature in certified balls |
| [`grkit-render`](crates/grkit-render/README.md) | CPU frame renderer: the first-person demo's Schwarzschild lens renderers (`fan`, `orbit`, `sling`), byte-identical to the Node originals; a Kerr camera by Mino-time closed forms (any spin and inclination, moving camera), its quadrature batched for SIMD and bit-identical to scalar; per-pixel redshift `g` and brightness (thin Keplerian Page–Thorne disc, bolometric `g⁴` or blackbody at `gT`) |
| [`grkit-methods`](crates/grkit-methods/README.md) | one interface for exact, approximate and data methods, each tagged with its domain and predicted error ([docs/methods.md](docs/methods.md)): exact Schwarzschild and Kerr, Born, the SR gravity patch, the thin-lens ring, and two holes by superposed boosted Kerr–Schild metrics (approximate); two SXS numerical-relativity runs as data (CC-BY 4.0); Kerr quasi-normal modes by Leaver's method (exact); TaylorT4 inspiral (approximate); renderer meta files carry the active method's tag |
| [`grkit-warp`](crates/grkit-warp/README.md) | a toy geometry: warp bubbles (Alcubierre, Natário) with the metric prescribed and the matter solved for, light and free fallers through them, and the horizons and Mach cone of a fast one ([docs/warp.md](docs/warp.md)) |
| [`grkit-exotic`](crates/grkit-exotic/README.md) | pictures of a white hole and of a warp bubble by several engines whose differences are measured ([docs/exotic-views.md](docs/exotic-views.md)): what comes out of the white hole is an assumption, named in each; the bubble's metric is prescribed. Also one warp trip as both ends and the traveller see it |
| [`grkit-waves`](crates/grkit-waves/README.md) | weak gravitational waves on their way past the Earth: free masses and rock in them, LIGO, Virgo, KAGRA and LISA with their noise, a hypothetical source that follows a drawing, and where on the sky a wave came from, by arrival times and by all that was recorded ([docs/labs.md](docs/labs.md#draw-a-gravitational-wave)) |
| `grkit-web` | what the labs on the site ask of the crates above, as WebAssembly with a plain C interface ([docs/labs.md](docs/labs.md)): orbits and plunges, where lensed light came from, a warp trip's four views, two holes that merge, a drawn wave and its recordings, and the energy that a split capsule brings back from a spinning hole |
| [`grkit-render-gpu`](crates/grkit-render-gpu/README.md) | the Kerr rays in WGSL, `f32`; outside the workspace and CI. Measured on a software adapter (llvmpipe) only: direct image within about 2.5e-5 rad, order 2 about 1.2e-3, order ≥ 3 up to 0.2 rad, so previews only; no redshift |

The Schwarzschild renderers are unchanged by the redshift work; for a shaded Schwarzschild picture use `grkit-render kerr 0 …`.

Also here: `tools/sxs/` (the SXS import script, and the labs' merger signal against eleven more runs), [`site/`](site/README.md) (the front page of the site, whose pictures and clips live on the branch `assets-only`), [`labs/`](docs/labs.md) (its labs, which run in the browser on `grkit-web`), [`labs/stellar/`](labs/stellar/README.md) (one with code of its own: stars of gas that collide under Newton's gravity, beside a compact remnant and a merger under Einstein's), `oracle/` (mpmath references and `oracle_check.py`), `tools/` (plots and the demo lens comparison), `docs/` (write-ups and tables), [`lean/`](lean/README.md) (Lean 4 proofs of what the algorithms claim, and a script that holds the code against them), and `srkit/` (SRKit as a git submodule).

## Build and test

```sh
git clone --recurse-submodules https://github.com/TonyXTYan/GRKit
cargo test --workspace --release
python3 oracle/oracle_check.py --check        # needs mpmath
cargo run --release -p grkit-render -- kerr 0.9 30 80 512 512 out.bin --fov=40 --ppm=out.ppm
```

The site, labs and all, on your own computer (needs Node 22 too):

```sh
labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site
```

The GPU crate builds on its own: `cd crates/grkit-render-gpu && cargo run --release --bin kerr-gpu -- 0.9 20 85 1024 1024 --fov=40`. CI (pushes to `claude/**` and pull requests) runs fmt, clippy, the workspace tests, a `wasm32` build of `grkit-schwarzschild`, the oracle check, and the comparison of the code with the proofs' formulas; a second workflow checks the proofs when `lean/` changes, a third the labs, in Node and in two browsers, when they or a crate change, and a fourth the solver and the runs of the stellar collision lab.

Notes for agents: [AGENTS.md](AGENTS.md). Settled results: `.ai/memory/results/`.

## Licence

MIT licence ([`LICENSE`](LICENSE)), the same as SRKit. `grkit-render-gpu` is MIT or Apache-2.0. Code and text were written with [Claude Code](https://claude.com/claude-code).
