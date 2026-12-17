# Ray tracing research, 17 Dec 2026 (Claude, cloud session)

Research only; nothing built or rendered. Tony asked (voice, 17 Dec) for full SR and GR ray tracing in
SRKit and GRKit, ideally authored in Blender, then narrowed it to research: Blender custom shaders, then
open-source renderers we could extend so others can try SR and GR effects easily.

- `notes.md` part 1: Blender routes (geometry-node light-cone warp, OSL camera, OSL materials, refraction
  shells, EEVEE, Cycles fork, external RenderEngine add-on), each with SR/GR effects, GPU support, catches.
- `notes.md` part 2: open-source renderers (Mitsuba 3, pbrt-v4, Cycles, LuxCoreRender) and existing
  relativistic codes (Gyoto, Odyssey, RayTraceGR.jl, rela-tracer, specRelTrace, OpenRelativity).

Open questions for Tony (recommendations, not decisions):
1. Base renderer: recommended Mitsuba 3 (Python integrator plug-in, spectral, Metal since 3.9.0). Tony said
   "not yet" on 17 Dec.
2. Whether the GR side consumes GRKit's shared metric/geodesic interface (being built in parallel threads).
3. RGB or spectral output for Doppler colour.

Not verified: Blender manual and 5.1–5.3 release notes were unreachable (OSL camera on Metal? 5.1 Raycast
shader node outputs?); licences of Mitsuba, pbrt, Cycles and LuxCore are from memory; the rest-frame
intersection trick and the isotropic-index shell approximation are derived, not tested against SRKit/GRKit.
