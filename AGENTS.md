# AGENTS.md

@.ai/coding-workspace.md
@.ai/user_profile.md

## Project

GRKit is the general-relativity sibling of SRKit: curved spacetime. Black holes, horizons, photon spheres, geodesics of massive bodies and of light, clocks and observers near a hole, and what such an observer sees (shadows, lensed skies, redshift). Tony asked for it on 15 Dec 2026; the repo is private for now.

**The boundary with SRKit.** SRKit (`TonyXTYan/SRKit`, the submodule `srkit/`) is flat spacetime. Its gravity work, the crate `srkit-gravity` (on SRKit's `claude/gravity-2026-12-15` branch, not yet on `main`), is "a gravity patch to SR, not GR" (Tony, 15 Dec 2026): one global inertial frame, weak fields only, with no horizons, no photon spheres and no strong lensing. Never describe `srkit-gravity` or anything in the SR game or its companion apps as general relativity. Everything that needs curved spacetime belongs here, and is labelled general relativity.

SRKit also has `srkit-gr` on `main`: closed-form Schwarzschild, Kerr, weak-field and Hawking scalars, with no geodesics, ray tracing or metric algebra. Whether it moves here is open (see the plan).

## Current phase: plan under review; first code for exact light

The draft plan is `PLAN.md` on the `claude/plan-2026-12-15` branch, for Tony to review. On 17 Dec 2026 Tony asked for exact gravitational lensing tested against SRKit's patch: `grkit-num`, `grkit-schwarzschild` and `grkit-match` (see `docs/lensing-vs-patch.md`). The same day he asked for Kerr and more metrics: `grkit-metric` (Kerr, Kerr–Newman, Reissner–Nordström, Kottler, Ellis; see its README). Nothing else is built until he says.

Build and test: `cargo test --workspace`; the oracle: `python3 oracle/oracle_check.py --check` (needs mpmath).

## SRKit

GRKit builds on SRKit the same way the demos do: the git submodule `srkit/`, pinned to SRKit `main`. Run `git submodule update --init` after cloning. Rust is pinned by `srkit/rust-toolchain.toml`. A change to SRKit is a commit in the SRKit repository; this repo then moves the submodule.

## Physics rules

- Back every physics number with a derivation or a check: an oracle row, a closed form from the literature, or an independent high-precision computation. Mark a claim that was argued but not tested as inferred.
- Follow SRKit's numerical contract where it applies: deterministic, pure-Rust `libm`, functions total (NaN outside the domain), small differences never formed by subtracting nearly equal numbers, each function stating its formula, domain, units, reference and accuracy.
- Prefer closed forms (elliptic functions) over numerical integration where the literature gives one, in the spirit of SRKit's rule that proper time is never integrated numerically. Where integration is used, say so and test it against a closed form.
- Coordinates are named in every API (Boyer-Lindquist, Kerr-Schild, ...). A radius is a coordinate radius unless it says proper distance.

## Branches

- `main` is Tony's. Don't push or merge to it until he says it is ready.
- Work goes on `claude/dev` or a dated topic branch off it (`claude/<topic>-<yyyy-mm-dd>`), merged into `claude/dev` once it works.
- Review other agents' branches (Codex, Antigravity) before merging, and report per branch what it changes, whether it worked, and what was merged or left out.

## AI workspace

- `.ai/memory/MEMORY.md` is the index of active memory files, one line each. Settled decisions go in `.ai/memory/results/`; superseded ones move to `.ai/memory/deprecated/`.
- Session notes and question logs go in `.ai/sessions/<yyyy-mm-dd>-<topic>/`. Open questions are Tony's to decide: recommend, don't settle them.
- `.ai/coding-workspace.md` and `.ai/user_profile.md` are links into Tony's local `ai-common` folder; they resolve on his Mac only.
