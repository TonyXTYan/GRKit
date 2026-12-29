# How coarse may the real-time merger rays be?

21 December 2026. On `claude/dev`; in `main` with [pull request 4](https://github.com/TonyXTYan/GRKit/pull/4). Result: [real-time merger flight](../../memory/results/2026-12-21-merger-realtime.md).

- **Where the steps go.** Nearly all of them belong to rays that hug a horizon back in time. A tolerance of 1e-4, and calling a ray captured once it is older than 80 M and within twice the horizon's radius, brought the mean on one frame from 141 steps to 24.
- **Too much.** An age limit of 80 M alone kills about 93% of the pixels. The same rule with 60 M and three radii changes about 3% of them.
- **Antialiasing** (share of pixels 8 levels or more off the reference): none 4.3 to 7.1%, 2 × 2 samples 1.2 to 3.3%, 3 × 3 samples 0.6 to 1.2%.
- **Not measured:** speed on a real graphics card.
