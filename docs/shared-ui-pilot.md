# Shared presentation review (all six GRKit labs)

All native full-page lab routes use the common presentation while mounting
GRKit's existing simulator and panel: **orbits, lens, warp trip, merger, draw
a wave and energy generator**. A link to the original full-page layout is
available at each route's `original.html`. All six embeds retain their
original interface and native URL/API. The front page retains its interactive
introduction, tutorials and recorded media/poster fallbacks. The common
catalogue supports search, topics, saving experiments, grouping, sorting,
list/grid density, descriptions and animated preview options in the compact View popup. The original
card nodes and the native visibility/reduced-motion playback controls remain.

The source in `labs/shared-ui/vendor/` is coordinated with SRKit from the V28
reference checkpoint (f394cd0). The generic adapter uses the existing
`open`, `place`, model and graphics definitions. The generated site's
content-addressed shared directory and native cache mark pin the corresponding
assets together; no network dependency on the prototype, private host
configuration, or other kit model is included. Optima is read from the device
if present; CMU Sans and Latin Modern Math fallback fonts carry their original
licenses. Numerical fields and UI controls have separate font roles.

## Declarative controls

`labs/shared-ui/registry.mjs` declares the role of every native parameter.
It supplies presentation and scope only, not a second copy of parameter values,
units, bounds, or physics. Any added native parameter must be classified to
build. The original controls move rather than being recreated, retaining
their handlers, conditional state and keyboard access.

- Orbits: Newtonian comparison and rotationally symmetric starting azimuth
  move to View; the clock, speed, heading, radius, spin and physical mass stay
  in their model roles.
- Lens: the invented background and image marker controls move to View;
  bending versus the straight comparison and genuine source/lens alignment
  remain physical controls. The native dark sky is independent of the paper
  appearance, while the ray diagram follows it.
- Warp trip: observer windows, physical metric, speed and distance stay with
  model/readings; numerical precision and backend are Advanced solver settings.
  The dark windows retain native rendering and the space-time chart follows
  the page. The prescribed metric is a toy geometry, not a propulsion plan.
- Merger: field of view, illustrative camera motion, pitch and comparison
  display move to View. Observer orientation/distance remain model controls:
  changing the orientation changes measured strain. The instantaneous remnant
  Kerr metric is not a claim that entire retarded light paths are exact.
- Draw a wave: exaggerated ground depiction and the globe camera move to View;
  detector selection, source position, motion and noise remain native model
  fields. No practical source is implied. The source is hypothetical and
  LISA a forecast.
- Energy generator: help and pace affect gameplay; both remain main controls.
  New game, pointer/keyboard actions, score and native numerical accounting are
  unchanged.

### Sharing and review

- Modern/Academic and System/Light/Dark/High contrast change appearance, not
  the model state; independent desktop panel supports left/right/hidden/popout
  and larger text. Native fixed-dark photographic windows remain dark.
- Export includes settings link, settings text and the native exporters. Links
  reproduce parameters in a fresh run: custom hand drawings, random state,
  scores/action history and the playback clock are not included. Named sources
  and presets can be reproduced; the original embeds retain native behaviour.
- Advanced contains solver/numerical accuracy and remaining model parameters;
  `?debug=1` adds opt-in diagnostics, not user-facing physics settings.
- Existing numerical, page and model tests cover all six labs, gestures,
  preset readings, original pages, embeds, explicit roles and settings
  round-trips, including conditional physics limits. Full browser tests at
  the native routes exercise readiness, each native interaction, theme and
  settings export/reopen, and original layout fallback.
- Build and test with the [labs guide](labs.md), and run
  `node --test labs/tests/catalogue-model.test.mjs` for browsing state; the local headless tests
  exercise native models. In this review environment a matching exact-dev
  frozen WASM was used as a test fixture because Rust was unavailable; it is
  not committed. Actual-browser and physical-device review remain separate
  acceptance gates. No native source calculation, shader, proof, or unit
  convention has changed in this completion pass.
- Review both independent branches before merging. Do not deploy the review
  branch directly.
