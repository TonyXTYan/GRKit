# AGENTS.md

## Project

GRKit is the general-relativity sibling of SRKit: curved spacetime. Black holes, horizons, photon spheres, geodesics of massive bodies and of light, clocks and observers near a hole, and what such an observer sees (shadows, lensed skies, redshift). Tony asked for it on 15 Dec 2026; the repo is public since 18 Dec 2026, so name no unreleased private project in its files, commits or site.

**The boundary with SRKit.** SRKit (`TonyXTYan/SRKit`, the submodule `srkit/`) is flat spacetime. Its gravity work, the crate `srkit-gravity` (now on SRKit's `main`), is "a gravity patch to SR, not GR" (Tony, 15 Dec 2026): one global inertial frame, weak fields only, with no horizons, no photon spheres and no strong lensing. Never describe `srkit-gravity` or anything in the SR game or its companion apps as general relativity. Everything that needs curved spacetime belongs here, and is labelled general relativity.

SRKit also has `srkit-gr` on `main`: closed-form Schwarzschild, Kerr, weak-field and Hawking scalars, with no geodesics, ray tracing or metric algebra. Whether it moves here is open (see the plan).

## Current phase: building on Tony's requests; plan still under review

The draft plan is `PLAN.md` on the `claude/plan-2026-12-15` branch (not merged), for Tony to review. Built so far on `claude/dev`, each on Tony's request (crate list and status in `README.md`, results in `.ai/memory/results/`):

- 17 Dec 2026: exact Schwarzschild lensing tested against SRKit's patch (`grkit-num`, `grkit-schwarzschild`, `grkit-match`; `docs/lensing-vs-patch.md`, `docs/demo-lensing/tables.md`); `grkit-metric` (Kerr, Kerr–Newman, Reissner–Nordström, Kottler, Ellis); `grkit-arrival` (prototype certified arrival on SRKit's integer clocks); `grkit-prec` (number types, closed-form Kerr orbits); `grkit-render` (the demo's lens renderers, then the Kerr camera).
- 18 Dec 2026: SIMD batching of the Kerr quadrature (bit-identical); `grkit-render-gpu` (WGSL `f32`, outside the workspace and CI, preview-grade); redshift and brightness for the Kerr camera; Antigravity's audit fixes (issues #1–#3) plus a Jacobi `sn cn dn` NaN fix.
- 21 Dec 2026: `grkit-methods`, one interface tagging every method exact / approximate / data with a tested domain (`docs/methods.md`); superposed boosted Kerr–Schild binaries (approximate), towards a binary merger demo; renderer meta files carry the method tag. Then the first data method: two SXS runs (0180, 0305) from Zenodo, checked against fits, the Kerr QNM and their own energy and kick. Then GRKit's own Kerr QNM solver (Leaver), a TaylorT4 3.5PN inspiral matched to the runs and driving the binary metric, and a merger demo on the Pages site with every regime labelled. Then the merger render made about 4× faster with the frames unchanged bit for bit (`Jet4`, four-lane forward mode for the metric and its derivatives), and an `f32` GPU preview of its rays.
- 23 Dec 2026: `grkit-metric` on `grkit-prec`'s wide types (`crates/grkit-prec/src/metric.rs`). New metrics must keep the rules under "Writing a metric that stays certified" in `crates/grkit-metric/README.md`, and `tests/f64_bits.rs` pins the `f64` results. Then fixes (launches from inside the photon sphere, the enclosure of 3m in `grkit-arrival`, the inspiral's own-spin flux, `Fixed`'s range, rounding below 2^−1022) and closed forms or better searches for disc crossings, lensed images, circular orbits, the Kerr azimuth, light times, sn cn dn and wide K, E: which method for which job, and why, is in `bench/numerics/PICKS.md`. `oracle/cas/` re-derives formulas in SymPy and compares the compiled code (`python3 oracle/cas/run.py`; not in CI; no Wolfram needed).
- 24 Dec 2026: measured inputs and conventions, in `grkit-metric`: `measured.rs` (holes, points and orbits known to an error bar, correlations kept, on SRKit's `srkit-uncertain`) and `conventions.rs` (the three signs of Misner, Thorne and Wheeler). Unit systems are SRKit's `systems.rs`. A σ is not a bound: never convert an `Uncertain` into a `Ball` or back.
- 25 Dec 2026: `grkit-bridges` (`docs/bridges.md`): maximal Schwarzschild and white-hole outflow, the charged bounce and the blueshift at r₋, throats and their matter. Keep the labels: an exact solution can still be an idealisation, and no text may suggest that a real black hole leads anywhere.
- 25 Dec 2026: `grkit-warp`, warp bubbles as a toy geometry (`docs/warp.md`). Always say that the metric is prescribed and the matter solved for; never present it as propulsion.
- 25 Dec 2026: `grkit-exotic` (`docs/exotic-views.md`), pictures of both. A picture of a white hole must say what is assumed to come out of it. `tools/exotic/media.py` makes them all; full sizes stay out of git. 26 Dec: its `voyage`, one trip from rest to rest seen from both ends and from aboard, and a section on the Pages site.

- 26 Dec 2026: a fourth lab, two black holes that merge. The signal is IMRPhenomD (`phenom_d.rs`), the sky and the orbit `coalescence.rs`. Keep apart what is post-Newtonian, fitted, data and illustration, on the page too: the added-up metric solves nothing between 10 M apart and 30 M after the peak. What draws a lab's windows on the graphics card is in `labs/parts/card.js`, for the trip and the merger alike. The merger's sky has a second program, for WebGPU (`labs/parts/merger-gpu.js`): a change to how a ray is followed goes into `coalescence.rs`, `merger-view.js` and `merger-gpu.js` alike, and both checks in `labs/tools` hold them together. The limits stand in the picture itself, on Tony's word: keep them there.
- 26 Dec 2026: a lab to draw gravitational waves in, on the new crate `grkit-waves` (the Earth, detectors, noise, where a wave came from), and a film of GW170814 with its pictures (`labs/tools/earth_film.mjs`). The drawn source is hypothetical: never say how it could be made. Say how much larger than life the ground's motion is drawn. The jelly picture of the whole Earth holds only for waves longer than it.
- 26 Dec 2026: three labs on the Pages site, in QMKit's layout (`labs/`, `crates/grkit-web`, `docs/labs.md`): orbits, a lens to drag, a warp trip. Call them labs in anything a visitor reads. No formula of relativity or gravity goes into a lab's script: it asks `grkit-web`, and what it shows is held to a second calculation in `labs/tests/numbers.test.mjs`. QMKit's files are changed only through `labs/tools/from_qmkit.mjs`.
- 26 Dec 2026: the intro at the top of the Pages site (`site/intro/`), an apple, two ants and a way through, in thin lines on the page's own dark ground, drawn in TeXCast. Three formulas in it, and the name and address at the end. Its ants walk computed geodesics, on feet that don't slide, which `site/intro/check.mjs` checks; `.github/workflows/intro.yml` builds the film. "Play with it" swaps the film for the same picture live on a canvas (`live.js`), where the apple turns by hand and the ants can start from elsewhere.
- 31 Dec 2026: the stellar collision lab, moved here from its own repository on Tony's word (`labs/stellar/`, its README says what is where). It has a page of its own beside the labs of `labs/all.js`. Its gas is Newtonian and has to be called so wherever it is shown; only the remnant and the merger are general relativity. Its remnant has its own rays in JavaScript, the one exception to the rule below that no lab's script holds a formula of relativity: `labs/stellar/gr/grkit.test.mjs` holds them to GRKit. Its saved runs are on `assets-only`, in `media/stellar/`.
- 26 Dec 2026: a game among the labs, the energy generator (Penrose's process with light, `crates/grkit-web/src/generator.rs`, `labs/generator.js`). Its rules may be made up, its physics may not: `docs/labs.md` says which is which.
- 2 Jan 2027: gas in the lens and the merger labs (`gas.rs` in `grkit-methods` and in `grkit-web`, `labs/parts/gas.js`, and `haze.js` for gas with a thickness). There is none until it is asked for. Where gas lies round two holes is a picture made of published rules, and pairs like GW150914 are expected to have none: keep both said in the lab. How gas is met, shifted and gathered stands in `coalescence.rs` with `gas.rs`, in `merger-view.js` and in `merger-gpu.js` alike, and for the lens twice in `haze.js`: change them together.
- 2 Jan 2027: a lab for gas that is pulled at by two holes, and not only laid out round them (`nested.rs` and `falling.rs` in `grkit-methods`, `falling.rs` in `grkit-web`, `labs/gas.js`). It falls, or is a flat fluid with a given warmth (`fluid.rs` in both crates, `labs/parts/fluid-gpu.js`, held to each other cell by cell by `labs/tools/check_fluid_gpu.mjs`: change both, and run it). Its view in 3D (`fluid-light.js`) borrows the merger lab's rays out of `merger-gpu.js`: after a change there run `check_fluid_light.mjs` as well. Its space is not the merger lab's: two fields that are added up make small discs fall apart that should not, so each hole stands in the field of the other. Use the sum for light and this for bodies. The card has the motion a second time (`labs/parts/fall-gpu.js`): change `flow`, `carry` and the blur there too, and run `labs/tools/check_fall_gpu.mjs`.
- 2 Jan 2027: a lab for two clouds of gas that collide (`clouds.rs` and `ball.rs` in `grkit-methods`, `clouds.rs` in `grkit-web`, `labs/clouds.js`). Its gravity is Newton's, and has to be called so wherever it is shown; only the limit of what a cloud can carry is general relativity. The card has the method a second time (`labs/parts/clouds-gpu.js`, `clouds-view.js`): change both, and run `labs/tools/check_clouds_gpu.mjs`.

Build something new only when Tony asks for it.

Build and test (as CI does):

```sh
git submodule update --init
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --release --locked
cargo build -p grkit-schwarzschild --target wasm32-unknown-unknown --release --locked
python3 oracle/oracle_check.py --check        # needs mpmath
python3 lean/bridge/compare.py                # needs mpmath: the code against the formulas proved in lean/
python3 lean/scripts/coverage.py              # the proofs' coverage map against the source
labs/tools/build_wasm.sh && node --test labs/tests/numbers.test.mjs labs/tests/site.test.mjs     # the labs; browsers only in CI
                                              # labs/stellar/ has its own checks: labs/stellar/README.md, .github/workflows/stellar.yml
```

`lean/` holds Lean proofs of what the algorithms claim ([lean/README.md](lean/README.md)). A change to a formula there means a change in `lean/bridge/model.py` and in the Lean file it copies; a new public function deserves a row in `lean/coverage.tsv`.

`crates/grkit-render-gpu` is excluded from the workspace (wgpu is heavy and CI has no GPU): build and run it from its own directory (see its README). CI (`.github/workflows/ci.yml`) runs on pushes to `claude/**` and on pull requests, one job, cancelling superseded runs; batch pushes and test locally first. `.github/workflows/pages.yml` builds the site from `site/`, `labs/` and `grkit-web` and publishes it to GitHub Pages on pushes to `main` that touch them or a crate; `.github/workflows/labs.yml` tries the built site in Chromium and WebKit; `site/render.sh` re-renders its Kerr pictures. The site's pictures and clips never go on a source branch: they live on the orphan branch `assets-only`, pinned by `assets-only.lock` (`site/README.md` has the steps). The results of long runs go there too, in `<topic>/<run>/` with a report, checksums and how to reproduce them, and a source branch only links to them; code and the reference values that tests read stay with the source. Only ever add commits to `assets-only`: never merge or rewrite it.

## SRKit

GRKit builds on SRKit the same way the demos do: the git submodule `srkit/`, pinned to a commit of SRKit `main` (GRKit uses only `srkit-core`, `srkit-gr` and `srkit-uncertain`). Run `git submodule update --init` after cloning. Rust is pinned to 1.85.1 by `rust-toolchain.toml` (the same pin as SRKit's). A change to SRKit is a commit in the SRKit repository; this repo then moves the submodule. The proofs in `lean/` take SRKit's `lean/` and `physlib_Relativity` through Lake, pinned apart from the submodule in `lean/lakefile.toml` and `lean/lake-manifest.json`: keep that SRKit pin at the submodule's commit.

## Physics rules

- Back every physics number with a derivation or a check: an oracle row, a closed form from the literature, or an independent high-precision computation. Mark a claim that was argued but not tested as inferred.
- Follow SRKit's numerical contract where it applies: deterministic, pure-Rust `libm`, functions total (NaN outside the domain), small differences never formed by subtracting nearly equal numbers, each function stating its formula, domain, units, reference and accuracy.
- Prefer closed forms (elliptic functions) over numerical integration where the literature gives one, in the spirit of SRKit's rule that proper time is never integrated numerically. Where integration is used, say so and test it against a closed form.
- Coordinates are named in every API (Boyer-Lindquist, Kerr-Schild, ...). A radius is a coordinate radius unless it says proper distance.

## Branches

- `main` is Tony's. Don't push or merge to it until he says it is ready.
- Work goes on `claude/dev` or a dated topic branch off it (`claude/<topic>-<yyyy-mm-dd>`), merged into `claude/dev` once it works.
- Review other agents' branches (Codex, Antigravity) before merging, and report per branch what it changes, whether it worked, and what was merged or left out.

## Working conventions

- Keep edits small and to the point; no broad refactors unless asked. Keep existing behaviour and public interfaces unless the task needs them changed.
- Add or update tests with every change of behaviour, and run the commands above before calling work done.
- If an instruction is ambiguous and a wrong guess would be hard to undo, ask Tony first.
- Agents commit only on their own branch in their own clone or worktree. A commit in Tony's working copy, and any merge into his branches, needs his word.

## Writing and decision records

- Write docs, comments and other text in British English.
- Settled decisions go in `.ai/memory/results/<yyyy-mm-dd>-<topic>.md`, each opening with its date and status (e.g. `Date: 18 Dec 2026. Status: settled.`), then a one-line summary, then the decision. Record one only when Tony asks or accepts it, not for mid-discussion work. What is built but still waits for his decision goes in `.ai/memory/project_<topic>.md`, and moves to `results/` when he has decided.
- When a result is superseded, move it to `.ai/memory/deprecated/` and prepend `> DEPRECATED YYYY-MM-DD: superseded by results/<new-file>.md — <reason>`. Never delete memory or deprecated files.

## AI workspace

- `.ai/` holds the agents' records; durable documentation goes in this file, the READMEs or `docs/`. Read `.ai/memory/MEMORY.md` first: it is the index of active memory files, one line each. Open only the files a task needs, and add a line for every new results file.
- `.ai/` is as public as the code: no private repository or project names, no paths of anyone's computer and no unpublished data, in notes and in commit messages.
- Session notes and question logs go in `.ai/sessions/<yyyy-mm-dd>-<topic>/`. Open questions are Tony's to decide: recommend, don't settle them.
