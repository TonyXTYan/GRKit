# Redshift and brightness in grkit-render

Date: 18 Dec 2026. Status: settled (built and tested on `claude/redshift-2026-12-18`). Details:
`crates/grkit-render/README.md`, section "Redshift and brightness".

- Asked by Tony (18 Dec 2026, voice, through the coordinator), alongside the SIMD/GPU work in a parallel thread.
- Per-pixel `g = (p·u_obs)/(p·u_emit)` from the conserved `λ = L/E` between stationary observers
  (`−p·u = E uᵗ(1 − Ωλ)`); the camera's own motion goes through SRKit's `aberrate` and `doppler_factor`, in two
  steps (camera → static → ZAMO) for a static-frame camera so the Wigner rotation is kept. Emitters: sky at
  infinity and a thin prograde Keplerian disc (Novikov–Thorne temperature, Page–Thorne closed form).
- Brightness by Liouville (`I_ν/ν³` invariant): bolometric `g⁴`, blackbody seen at `gT`, CIE 1931 colour to linear
  sRGB. Point-source `D²` follows from drawing stars as sky patches, with no extra rule.
- Disc crossings in closed form (Jacobi `cn` zeros, inverse Carlson radial time by Newton in `1/r`).
- Tested: static camera sky `1/√(−g_tt)` 6.4e-16; flat limit vs SRKit Doppler 3.8e-15; face-on disc vs BPT 6.1e-16
  (a = 0 equals Schwarzschild); disc crossings vs `grkit-metric` integrator 5.7e-11 in r; Page–Thorne vs its
  integral 1.1e-12; Liouville and colour table; Schwarzschild sling `Boost` vs SRKit 1e-13.
- Kept: the Schwarzschild sling's laser intensity is linear in the frequency factor (Node convention), so its
  frames stay byte-identical to Node. Schwarzschild shading goes through `kerr 0`.
- Inferred, not tested: agreement with published Kerr disc images (by eye only). Not modelled: thick discs, limb
  darkening, returning radiation.
