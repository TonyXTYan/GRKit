# Merger render speed-up (21 Dec 2026)

Branch `claude/merger-speed-2026-12-21`, off `claude/dev` d501a71. Results: `.ai/memory/results/2026-12-21-merger-speed.md`.

## Measured (4-core cloud Xeon, rough)

| frame (regime) | before | after | bit-identical |
|---|---|---|---|
| 0 (inspiral) | 7.2 s | 1.8 s | yes |
| 80 (inspiral) | 9.8 s | 2.3 s | yes |
| 150 (band) | 21.1 s | 5.2 s | yes |
| 190 (band) | 37.4 s | 9.0 s | yes |
| 200 (band) | 32.6 s | 7.9 s | yes |
| 210 (remnant) | 26.1 s | 6.3 s | yes |
| 237 (remnant) | 3.8 s | 1.1 s | yes |

224×126. Whole movie (238 frames) 14.8 min; 7 570 rays/s on 4 cores. Plus 20 frames at 112×63, all identical.

## High-resolution proposal (not run; Tony's call)

Cost is close to proportional to pixels (steps per ray do not grow much with resolution: inferred from the ray
statistics at 112×63 and 224×126, which agree). 238 frames, `f64` CPU path:

| size | rays | here (4 cores) | Tony's Mac (inferred, ±2×) |
|---|---|---|---|
| 448×252 (the site's display size, native) | 2.7e7 | ~1 h | ~5–10 min |
| 896×504 | 1.1e8 | ~4 h | ~25–40 min |
| 1280×720 | 2.2e8 | ~8 h | ~50–80 min |
| 1920×1080 | 4.9e8 | ~18 h | ~2–3 h |

The Mac figure assumes a recent Apple Silicon laptop with about 12 performance cores, each 2–3× a cloud vCPU on this
scalar `f64` code. Not measured: time one frame there first
(`cargo run --release -p grkit-render --example merger_frames -- /tmp/m 1280 720 190`).

Recommendation: 1280×720, 238 frames, `f64` CPU on the Mac; first a quick `merger-gpu` run there, which both
previews the framing and measures Metal's `f32` error against `f64`. The cloud container can be reclaimed during an
8 h run (`merger_movie` resumes from frames on disk, but `/tmp` does not survive a rebuild).
