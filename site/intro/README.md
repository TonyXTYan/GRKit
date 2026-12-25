# The intro

Forty seconds, with a rest after each beat to read it, and shorter cuts of the same film. The page plays the one of 20 seconds. Thin lines on a dark ground draw a head and an apple; the apple falls and lies still; we go in on it, and its outline sweeps round into a surface; two ants walk on it and meet. A hole opens. One ant takes the tunnel and the other walks round, and they meet again on the other side. A formula writes itself over each part, or beside it, and fades: g beside the fall, the geodesic equation with the ants, the wormhole's metric with the tunnel. The name and the address come last. The last picture is the first, so it can play round and round, and rest there.

It is a deck of one slide in [TeXCast](https://github.com/TonyXTYan/TeXCast), LaTeX with animations:

- `intro.tex` is the slide. Its ten steps are the beats of the story, with their lengths in seconds.
- `apple.js` draws the picture for any time `t`, as SVG, with a small camera of its own for the surface. TeXCast plays it in the browser and films it, and sets a still for each step in the PDF, which makes the PDF the storyboard.
- `letters.py` turns the formulas, the name and the address, set by LaTeX, into the outlines that `apple.js` draws. Run it after changing one.
- `pace.mjs` makes the shorter cuts, of 30, 20 and 15 seconds: the same film, its beats played faster and its rests kept shorter.
- `check.mjs` checks what the picture claims.

The look, lines that draw themselves and one figure turning into the next, follows the animations that [Manim](https://github.com/ManimCommunity/manim) makes. The drawing is original.

## What is computed

- **The fall** has one constant acceleration, so the outlines that the apple leaves at equal times are 1 : 3 : 5 : 7 apart, and the arrow g beside it stays the same. The bounces keep the same acceleration, and each leaves with 0.4 of the speed that it came with.
- **The ants' paths are geodesics of the drawn apple**, a surface of revolution, integrated from its shape. The two set off side by side and parallel, each straight ahead, and the curvature alone closes the gap between them (the dashed line). `check.mjs` holds the paths to Clairaut's relation, and checks separately that they bend only along the surface's normal.
- **One through, one round.** The ant outside follows a geodesic too, from where the two stood to the far mouth: 2.97 radii. The one in the tunnel goes 2.04. Both walk at one speed, so the first is out before the other is there and goes to meet it, and the place where they meet follows from the two lengths. The tunnel is also shorter than the shortest way round between its mouths, found by setting off in every direction, and as wide along its length as Ellis's wormhole, r² = b² + k²l².

## The formulas

- **ẍᵘ + Γᵘₐᵦ ẋᵃ ẋᵝ = 0**, the geodesic equation. The Γ here are those of the apple's surface, and a dot is a derivative by the length walked. It is the equation that `rate()` integrates.
- **ds² = −c² dt² + dℓ² + r(ℓ)² dΩ²**, the metric of Morris and Thorne for a wormhole that pulls on nobody who stands still in it, in GRKit's signature (− + + +). With r(ℓ)² = b² + k²ℓ² it is Ellis's for k = 1.

The tunnel is a picture of a slice of that metric, at one time and through the middle: dℓ² + r(ℓ)² dφ². It isn't an exact copy. ℓ is measured along the middle of the tunnel and not along its wall, which makes the wall up to 1.3 % longer, and the tunnel bends, so that a line along its inner or outer side is shorter or longer than one along the middle: by less than 10 % over most of it, and by up to 24 % near the first mouth. A hole through an apple is also a short cut through the space around the surface, which a wormhole doesn't need.

## Building it

    site/intro/build.sh /tmp/intro

This writes `intro.mp4`, its poster `intro.jpg`, the shorter cuts (`intro-30.mp4`, `intro-20.mp4`, `intro-15.mp4`), the storyboard `intro.pdf`, and `intro.html`, which plays by itself in a browser (press the right arrow for each beat). It fetches TeXCast at a fixed commit. It needs LuaLaTeX with Beamer, latexmk, Poppler, librsvg, pypdf, Node.js, ffmpeg and Chrome; `.github/workflows/intro.yml` has the packages for Ubuntu, and builds the film on GitHub whenever this folder changes (artifact "intro").

The page plays the copy of `intro-20.mp4` on the branch `assets-only`, as `media/intro.mp4` (the other cuts and the earlier versions are there too, in `intro-cuts/`): put a new film there and move the lock, as [`../README.md`](../README.md) says.
