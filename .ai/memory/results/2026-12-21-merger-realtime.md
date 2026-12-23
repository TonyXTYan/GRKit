# Real-time merger flight: sky maps

Date: 21 Dec 2026. Status: built on `claude/merger-realtime-2026-12-21`, not merged; measured on a software GPU only.
Details: `crates/grkit-render/README.md` ("Sky maps for real-time flight") and `crates/grkit-render-gpu/README.md`
("Sky maps and views for real-time flight").

- Asked by Tony (21 Dec 2026): fly around the merger in real time like demo_GRKit_first_person; then "Start building
  both in your cloud. but no speed test on mac yet." (both: rails maps and live GPU flight).
- Design: one sky map per event for the normal observer (cube plus an inset on the binary), so turning and boosts are
  exact and free (rotation, aberration, Doppler); only moving through spacetime needs a new map.
- Preview settings (rtol 1e-4, hug rule: older than 80 M and within 2 √(r₊² + a²)) are used only by the real-time
  paths; the movie and `Tracing::REFERENCE` are unchanged. The `f64` reference stays the oracle.
- Measured (llvmpipe, 4 cloud cores): maps 0 fate changes, median direction error ≤ 8e-5 rad; map plus view 1.4–4.2 % of
  pixels off by ≥ 8 levels against the `f64` direct reference. Speed on a real GPU not measured (Tony's call to wait).
