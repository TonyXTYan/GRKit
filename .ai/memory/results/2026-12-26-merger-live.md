# The merger lab, live: WebGPU, an eye that goes anywhere, and holes that change while they fall

- **Date:** 26 Dec 2026
- **Status:** built, tested, merged into `claude/dev` (PR 32, 26 Dec 2026)

**Asked:** a merger that runs live in the browser so that its parameters can be tweaked, and "we should just state those limits clearly in the web page" (Tony, 26 Dec 2026).

**Decided**

- The rays stay those of `coalescence.rs`, whose closed form for the gradient takes about a hundredth of the arithmetic of `grkit-render-gpu`'s kernel and knows any masses and spins. They are ported to WGSL (`labs/parts/merger-gpu.js`), and WebGL 2 stays as the fallback.
- WebGPU's gain is that rays need not be one a pixel: a net of rays 4 pixels apart, a cubic between them where it is smooth, and a ray for each pixel elsewhere. A quarter to a third of a ray a pixel, with the errors of a ray for every pixel.
- The pixels are read back as numbers and put on the page's own canvas. Chromium without a graphics card loses its device as soon as a WebGPU canvas is copied, so the shorter way could not have been tested in CI.
- Other masses or spins no longer start the fall again. The time stays as far from the peak as it was.
- The eye's distance (20 to 120 GM/c²), the width of its view, and whether it goes round with the holes are settings. An eye that goes round is another hovering eye at each moment, and the lab says so: at 40 GM/c² none could move that fast.
- When a ray counts as captured now goes by its age less the eye's distance. By its age alone the last hole's disc grew with distance.
- The limits stand in the picture: beside it where there is room, on it where there is none, and in the words of the page.

**Measured:** docs/labs.md, docs/methods.md §11. Worst of 25 skies: 3.0e-4 rad for 99% of the pixels, none on another end.

**Not tested:** a real graphics card and so any speed, Safari itself, a phone.
