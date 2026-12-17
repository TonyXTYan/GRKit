# Blender routes for SR and GR rendering — research notes (17 Dec 2026)

Status: research only, nothing built or rendered. "Read" = I read the source; "inferred" = my derivation or judgement, untested.
Blocked to my fetcher: docs.blender.org manual pages, projects.blender.org, and the 5.1–5.3 release notes. So
I could not confirm whether the OSL camera now runs on Metal, nor what the 5.1 Raycast shader node returns.

## Physics that every route has to reproduce
Observer event (t_o, x_o), velocity u. Image = intersection of the observer's past light cone with every worldline.
- Retarded time, uniform motion x(t) = x0 + v t. With d = x0 + v t_o − x_o and τ = t_o − t_e:
  |d − v τ| = c τ  ⇒  (c² − v²) τ² + 2 (d·v) τ − d² = 0  ⇒  τ = [−d·v + √((d·v)² + (c² − v²) d²)] / (c² − v²).
  Closed form, so it fits in geometry-node maths. Accelerating worldlines need iteration (or SRKit).
- Aberration: boost the null separation (−cτ, r), r = x(t_e) − x_o, into the observer frame:
  r'_∥ = γ (r_∥ + u τ), r'_⊥ = r_⊥. |r'| = c τ', so the event stays on the cone; a straight camera ray in the
  observer frame hits it. Terrell rotation then appears by itself.
- Doppler, photon direction n = −r̂ (scene frame): D = ν_o/ν_e = γ_o (1 − β_o·n) / [γ_e (1 − β_e·n)].
  Specific intensity I_ν ∝ D³ at the shifted frequency, bolometric ∝ D⁴; point sources D² (project rule).
- GR: bent null geodesics; g = (k·u)_obs / (k·u)_em. Schwarzschild in isotropic radius ρ is conformally flat, so
  rays obey Fermat with n(ρ) = (1 + r_s/4ρ)³ / (1 − r_s/4ρ), and Bouguer's n ρ sin ψ = b gives the impact
  parameter at any point (inferred from the standard isotropic metric; not checked against GRKit yet).

## Routes
1. Geometry nodes (+ Python handler) warp onto the past light cone, standard camera. Any engine, any GPU.
   SR: retarded positions + boost (aberration, apparent shape) exact at vertices; Doppler/searchlight via shader
   nodes (Blackbody(T·D), strength × D^k) from a per-vertex D attribute. Starfield: World shader remaps the
   lookup direction with the inverse aberration formula and tints by D.
   GR: no. Catches: only right for self-luminous or ambient-lit scenes (lights, shadows, reflections are computed
   in the warped geometry, which is unphysical); meshes need subdivision (straight edges map to curves);
   accelerating worldlines need per-vertex Newton (Repeat zone) or SRKit's Python binding in a frame handler;
   wide aberrated fields need a panoramic camera (Cycles has them; EEVEE reportedly gains them in 5.3, unverified).
   Effort: days. (This is the "polygon rendering" route in the relativistic-visualisation literature.)
2. Cycles OSL custom camera (Blender 4.5+). Read: shader maps sensor P.x,P.y (+ two randoms in N.x,N.y) to
   pos, dir and throughput T; T = 0 skips the ray; CPU and OptiX only (4.5 notes, devtalk post); ray
   differentials and inverse mapping broken. One straight ray per pixel.
   SR: exact aberration for a camera moving through a static scene; searchlight via T. Doppler colour shift no
   (T scales, it can't shift a spectrum). Retarded time no (no per-ray time out).
   GR: integrate the geodesic inside the shader until it leaves the strong-field region, then launch the
   asymptotic straight ray: correct lensing of things far away, black for captured rays (T = 0). Anything inside
   the region (disc, nearby objects) can't be hit. Catch: on an Apple Mac this is CPU-only.
   Effort: a day or two for a working shader.
3. OSL material shaders / Script node. Read: CPU and OptiX only; trace() is CPU only, has no "shade" option and
   "cannot be used instead of lighting", so a shader can't fetch the colour along a bent path; OSL can't define
   closures (BlenderArtists thread). So no ray bending from materials. Useful only for Doppler maths in shaders,
   which plain shader nodes also do on every GPU.
4. Stacked refraction shells (stock Cycles, all GPUs). Nested spheres with Refraction BSDF and IOR ratios from
   n(ρ) approximate Schwarzschild lensing, including an emissive disc inside. Community renders exist
   (BlenderArtists). Catches: discretisation error, many transmission bounces, slow near the photon sphere, no
   Kerr (not conformally flat, no scalar index), redshift only via Bouguer maths in nodes. Inferred, untested.
5. EEVEE. No OSL, no user GLSL inside materials; only shader nodes. Gets route 1 (real time) and nothing else.
6. Cycles source patch (fork). Kernel is shared by CPU, CUDA, OptiX, HIP, Metal, oneAPI. Replace the single
   straight intersection with segment marching: each segment a BVH query, with the segment's time set from the
   light-cone time so motion-blurred geometry gives retarded positions. Covers SR and GR with Cycles materials.
   Catches: weeks to months, custom Blender builds, rebase every release, motion-step accuracy. Inferred.
7. External engine via bpy.types.RenderEngine. Read (API docs): render(depsgraph), view_update/view_draw for the
   viewport, begin_result/update_result/end_result to return pixels, bl_use_preview etc. Add-on exports meshes,
   simple materials and animated transforms (as worldlines), calls our Rust tracer (Python binding or
   subprocess), writes the image back. Full control: SRKit worldlines and exact clocks, GRKit metrics and
   geodesics, spectral colour. Catches: we reimplement materials and lights (a subset), denoising is ours.
   Effort: about 1–2 weeks for an emissive/diffuse MVP once the tracer exists (inferred).

## Recommendation
Short term: route 1 as a quick SR look in Blender (both engines, Mac GPU). Long term: route 7 with our own
SR+GR tracer, which is the only route that does bent rays, discs, redshift and retarded time together.
Skip the Cycles fork. Use route 2 only if a lensed-background shot is wanted soon.

## Sources
- Blender 4.5 Cycles release notes (custom OSL cameras, CPU and OptiX): https://developer.blender.org/docs/release_notes/4.5/cycles/
- Blender 5.0 Cycles release notes (OSL camera UI, aperture change): https://developer.blender.org/docs/release_notes/5.0/cycles/
- Cycles OSL Camera feedback thread (inputs/outputs, limits): https://devtalk.blender.org/t/cycles-osl-camera-feedback/38039
- Blender 3.5 Cycles release notes (OSL on OptiX, limitations): https://developer.blender.org/docs/release_notes/3.5/cycles/
- OSL manual page (trace CPU-only, no shade, OptiX limits): https://www.blender.org/manual/en/render/shader_nodes/osl.html
- Manual change for OptiX OSL: https://lists.blender.org/pipermail/bf-docboard-svn/2022-December/006741.html
- RenderEngine API: https://www.docs.blender.org/api/3.0/bpy.types.RenderEngine.html
- Gravitational lensing in OSL thread: https://blenderartists.org/t/is-there-any-way-of-doing-gravitational-lensing-in-osl/1133117
- Standalone GLSL Schwarzschild tracer (not Blender): https://publish.obsidian.md/h1m3/Articles/Relativistic+raytracing
- Blender 5.3 report (EEVEE panoramic cameras; third party, not the official notes): https://www.linuxjournal.com/index%2Ephp/node/1341478

---
# Part 2 (17 Dec, 07:55Z ask): open-source renderers to extend instead of writing our own

## A derivation that makes ordinary tracers usable for SR
For an object in uniform motion, Lorentz-transform each backward camera ray (a null line) into that object's
rest frame. There the object is static, so an ordinary BVH intersection with a straight ray gives the exact
emission event (retarded time, apparent shape, Terrell rotation) with no time-dependent BVH. Do this per moving
object; among hits, keep the latest emission time (the event nearest the observer on the past cone). Doppler
from the two frames' k·u. Accelerating objects: piecewise-uniform segments or segment marching. Inferred, untested.

## Bases we could extend
| Base | Licence | GPU on an Apple Mac | Can rays bend without a fork? | Spectral (true Doppler) | Blender link |
|---|---|---|---|---|---|
| Mitsuba 3 (3.9.1, Aug 2026) | BSD-style (from memory) | Yes: metal_* variants since 3.9.0 (release notes) | Yes: Python integrator loops scene.ray_intersect per segment (docs; maxt behaviour to check) | Yes, spectral variants 360–830 nm | mitsuba-blender exporter (BSD-3, last push Jan 2025, tested on Blender 3.3/3.6) |
| pbrt-v4 | Apache 2.0 (from memory) | No: GPU is CUDA + OptiX only | Yes, but by C++ edit (it's the textbook, very readable) | Always point-sampled spectra | Only via assimp exporter |
| Cycles (fork or standalone) | Apache 2.0 (from memory) | Yes, Metal | No: kernel patch | No (RGB) | It is Blender's own engine; fork means custom builds |
| LuxCoreRender 2.10 (May 2025) | Apache 2.0 (from memory) | Unclear: CUDA or OpenCL; macOS ARM builds exist | No: kernel patch | No (RGB, from memory) | BlendLuxCore render engine, Blender 4.2+ |

## Existing relativistic renderers (reuse ideas or test against)
- Gyoto (Observatoire de Paris): GR orbits and images, plug-in metrics incl. Python, GPLv3 (copyleft), CPU, astrophysical objects not meshes.
- Odyssey: CUDA Kerr geodesics + radiative transfer with redshift; licence not stated in the paper text I read.
- RayTraceGR.jl: Julia, MIT, "arbitrary metrics" (Minkowski and Kerr–Schild built in), analytic objects only.
- rela-tracer: C++, MIT, stochastic SR tracer with per-object rest frames, Doppler, headlight, delays in glass and mirrors. Closest SR match; small project.
- specRelTrace: Python/OpenGL SR viewer, aberration + Doppler; no licence stated.
- OpenRelativity (MIT Game Lab, fork vm6502q): Unity, MIT, Lorentz contraction and Doppler in shaders, approximate lensing of distant objects; not a past-light-cone renderer.
None of these imports Blender scenes.

## Recommendation (part 2)
Base on Mitsuba 3: SR and GR as a Python integrator plug-in (no fork), true spectral Doppler, Metal on Mac and
CUDA elsewhere, "pip install mitsuba" for anyone who wants to try, Blender via the existing exporter. Keep pbrt-v4
as the cross-check, rela-tracer and Gyoto as references, and SRKit/GRKit as the oracle.
Catches: Mitsuba has no animated geometry I know of (from memory) so moving objects come through the rest-frame
trick or our own shape plug-in; GPU intersection is single precision; the Blender exporter needs updating for 5.x.

## Sources (part 2)
- https://mitsuba.readthedocs.io/en/v3.9.1/release_notes.html
- https://mitsuba.readthedocs.io/en/stable/src/key_topics/variants.html
- https://mitsuba.readthedocs.io/en/latest/src/rendering/scripting_renderer.html
- https://awesome.ecosyste.ms/projects/github.com%2Fmitsuba-renderer%2Fmitsuba-blender
- https://pbrt.org/users-guide-v4
- https://pharr.org/matt/blog/2020/08/19/pbrt-v4-released
- https://digitalproduction.com/2025/05/21/luxcorerender-2-10-back-on-track-with-cross-platform-support-and-python-integration/
- https://gyoto.obspm.fr/
- https://ar5iv.labs.arxiv.org/html/1601.02063
- https://github.com/eschnett/RayTraceGR.jl
- https://github.com/c-weis/rela-tracer
- https://github.com/freemeson/specRelTrace
- https://github.com/vm6502q/OpenRelativity
