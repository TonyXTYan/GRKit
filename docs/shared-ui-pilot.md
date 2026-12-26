# Shared presentation pilot (review only)

The two native full-page routes `lab/orbits/` and `lab/merger/` use the shared
V28 presentation on the existing simulator; the other four labs and all six
embeds retain the original interface for this review. The front-page catalogue
continues to use all six native routes, compact Modern/Academic catalogue tiles and recorded media/poster fallback. The shared routes offer an Original layout link to their existing full-page interface.
The native calculations, shaders, WASM API, source notes and numeric export
formats are deliberately unchanged.

The shared presentation source in `labs/shared-ui/vendor/` is coordinated with
SRKit's pilot from the V28 reference checkpoint (f394cd0). Its generic adapter
uses the existing `open` and `place` modules and existing native panel,
renderer and state. The generated site's content-addressed shared directory
and native cache mark pin the corresponding assets together; no network
dependency on the prototype, no private host configuration, and no other kit
models are included. Optima is read from the device if present; the included
CMU Sans and Latin Modern Math fallback fonts have their original licenses.
Numerical fields and native UI controls have separate font roles.

## Review checklist

- Switch Modern/Academic and System/Light/Dark/High contrast while paused;
  confirm the model state and existing numerical readings do not change.
- The independent panel scrolls on wide desktop; view preferences include
  left/right/hidden/popout, large text and live rendering controls.
- Settings link and settings text live in Export; links reproduce *parameters*
  in a fresh run, not the playback clock or random run state. The native
  embeddable frame and current-view SVG remain available.
- Advanced remains the model/solver controls; `?debug=1` adds opt-in diagnostic
  timing. Merger's scope note distinguishes approximate backward ray paths
  from the instantaneous Kerr metric; no physical model is changed.
- Run the full native build and browser tests (see [labs guide](labs.md)).
  The local headless tests exercise the unchanged native model; browser checks
  of the shared adapter and physical-device accessibility remain a review gate.
  In this pilot environment the same-revision frozen WASM was used as a test
  fixture because the Rust toolchain was unavailable; it is not committed.
- Review both independent branches before extending to the remaining four GRKit
  labs. Do not publish or merge the pilot prior to approval.
