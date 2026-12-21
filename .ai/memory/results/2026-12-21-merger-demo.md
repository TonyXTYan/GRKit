# Merger demo on the Pages site

Date: 21 Dec 2026. Status: built and published from `claude/dev` at Tony's word ("Do all three", 21 Dec 2026).
Details: `docs/methods.md` section 9, `crates/grkit-render/src/merger.rs`, `site/render-merger.sh`.

- SXS:BBH:0305 from 40 M, 20° above the plane, rays traced backwards through one time-dependent metric. Regimes by the
  retarded time at the holes: approximate (superposed Kerr–Schild on the 3.5PN orbit, d > 10 M), approximate band
  (t_h = 2818 M to t_c + 30 M; superposition on the run's horizon tracks, blended into the remnant; merger not
  modelled), exact (Kerr with the run's remnant mass and spin). Strain chart is data.
- Capture is called at 1.08 √(r₊² + a²) and at 300 M of age, because backward rays hug the horizon in ingoing
  Kerr–Schild coordinates. Picture-only choice; its effect on the shadow edge is inferred small, not measured.
- 238 frames at 224×126, about 8–15 s a frame on 4 cores.
