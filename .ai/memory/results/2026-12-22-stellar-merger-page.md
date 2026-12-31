# Stellar collision: the merger page

Date: 22 Dec 2026. Status: settled, in the lab's own repository; moved here with it on 31 December.

A chip among the models opens a rendering page in `merger/`. The lab owns its controls and page. The flight scene supplies a versioned rendering payload on the same Pages origin, including the reference ray maps, WebGPU kernels and WebGL playback. This keeps both views on the same rendering implementation without bundling the flight interface.

A missing or incompatible manifest affects the sandbox only. The other three models remain standalone. The binary approximation is distinct from the SPH data and the Schwarzschild control. Use `labs/stellar/tests/merger-view.cjs` to check playback, controls, still export and the flight hand-off.
