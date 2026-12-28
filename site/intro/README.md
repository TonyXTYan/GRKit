# The intro

Forty seconds, with a rest after each beat to read it, and shorter cuts of the same film. The page plays the one of 20 seconds. Thin lines on a dark ground draw a head and an apple; the apple falls and lies still; we go in on it, and its outline sweeps round into a surface; two ants walk on it and meet. A hole opens. One ant takes the tunnel and the other walks round, and they meet again on the other side. A formula writes itself over each part, or beside it, and fades: g beside the fall, the geodesic equation with the ants, the wormhole's metric with the tunnel. The name and the address come last. The last picture is the first, so it can play round and round, and rest there.

It is a deck of one slide in [TeXCast](https://github.com/TonyXTYan/TeXCast), LaTeX with animations:

- `intro.tex` is the slide. Its ten steps are the beats of the story, with their lengths in seconds.
- `apple.js` draws the picture for any time `t`, as SVG, with a small camera of its own for the surface. TeXCast plays it in the browser and films it, and sets a still for each step in the PDF, which makes the PDF the storyboard.
- `letters.py` turns the formulas, the name and the address, set by LaTeX, into the outlines that `apple.js` draws. Run it after changing one.
- `pace.mjs` makes the shorter cuts, of 30, 20 and 15 seconds: the same film, its beats played faster and its rests kept shorter.
- `live.js` is the same picture to play with, on a canvas in the page (below).
- `check.mjs` checks what the picture claims.

The look, lines that draw themselves and one figure turning into the next, follows the animations that [Manim](https://github.com/ManimCommunity/manim) makes. The drawing is original.

## What is computed

- **The fall** has one constant acceleration, so the outlines that the apple leaves at equal times are 1 : 3 : 5 : 7 apart, and the arrow g beside it stays the same. The bounces keep the same acceleration, and each leaves with 0.4 of the speed that it came with.
- **The ants' paths are geodesics of the drawn apple**, a surface of revolution, integrated from its shape. The two set off side by side and parallel, each straight ahead, and the curvature alone closes the gap between them (the dashed line). `check.mjs` holds the paths to Clairaut's relation, and checks separately that they bend only along the surface's normal.
- **One through, one round.** The ant outside follows a geodesic too, from where the two stood to the rim of the far mouth: 2.70 radii. The one in the tunnel is at that rim after 2.12. Both walk at one speed, so the first is out before the other is there and goes to meet it, and the place where they meet follows from the two lengths. The first one walks on the tunnel's wall, along a geodesic of Ellis's surface, dℓ² + r² da²: r² da/ds keeps its value, which is chosen so that the ant comes out facing the other. That takes it a third of a turn round the tunnel. The tunnel is also shorter than the shortest way round between its mouths, found by setting off in every direction, and as wide along its length as Ellis's wormhole, r² = b² + k²l².

## The ants

Each ant is a body in three dimensions, drawn by `ant()`: four rounded parts, six legs with a knee each, and two feelers. The light falls on it from where it falls on the apple. The edges between its shades are exact: they are the lines on an ellipsoid along which the light falls equally squarely.

It stands on the apple, or on the tunnel's wall, with its back along the normal and its body along its path. `gait()` counts its steps by the way that it has walked and not by the time, so the legs keep pace with the ground at any speed of the film. Three legs stand while the other three swing, as real ants walk. A foot is put down where the body will be over it halfway through its stand, on the real surface below that place, and it stays there until it is lifted: no foot slides. It keeps off the holes. Whenever an ant stands still, all six feet are down. `check.mjs` follows every foot along both ways and checks this.

The ants are larger than ants on an apple would be, 0.34 of its radius, so that one can see them walk. Their size plays no part in the paths, apart from where they stop, head to head.

## To play with

"Play with it" on the page swaps the film for the picture itself, at the moment where the film was. Drag the apple, or press the arrow keys, to turn it. The slider goes to any moment. A ring marks where each ant starts: drag one, or press the arrow keys with Shift, and both start from somewhere else, always side by side and parallel. The page then works out again their geodesics, where they meet, and with that the near mouth, the way round, the far mouth and the tunnel between them. The other ant always sets off for the far side at the same angle, and the far mouth is where its geodesic gets there.

How far the rings go is set so that the tunnel stays clear of the stem and the ants of each other (`MAY` in `apple.js`). `check.mjs` checks the corners of that range as it does the film.

`apple.js` still draws it, as SVG, and `live.js` puts that text on the canvas: 40 lines that know the few elements which `apple.js` writes. A browser would take too long to build so much SVG afresh for each frame. The time runs as in the cut of 20 seconds (`BEATS` in `apple.js`). TeXCast's own player can play a deck by itself, but doesn't yet start on its own, take each step's time and repeat, all three; when it does, it can take over `clock()` and the few lines of `frame()` that use it.

## The formulas

- **ẍᵘ + Γᵘₐᵦ ẋᵃ ẋᵝ = 0**, the geodesic equation. The Γ here are those of the apple's surface, and a dot is a derivative by the length walked. It is the equation that `rate()` integrates.
- **ds² = −c² dt² + dℓ² + r(ℓ)² dΩ²**, the metric of Morris and Thorne for a wormhole that pulls on nobody who stands still in it, in GRKit's signature (− + + +). With r(ℓ)² = b² + k²ℓ² it is Ellis's for k = 1.

The tunnel is a picture of a slice of that metric, at one time and through the middle: dℓ² + r(ℓ)² dφ². It isn't an exact copy. ℓ is measured along the middle of the tunnel and not along its wall, which makes the wall up to 1.4 % longer, and the tunnel bends, so that a line along its inner or outer side is shorter or longer than one along the middle: by less than 10 % over more than half of it, and by up to 27 % near the first mouth. A hole through an apple is also a short cut through the space around the surface, which a wormhole doesn't need.

## Building it

    site/intro/build.sh /tmp/intro

This writes `intro.mp4`, its poster `intro.jpg`, the shorter cuts (`intro-30.mp4`, `intro-20.mp4`, `intro-15.mp4`), the storyboard `intro.pdf`, and `intro.html`, which plays by itself in a browser (press the right arrow for each beat). It fetches TeXCast at a fixed commit. It needs LuaLaTeX with Beamer, latexmk, Poppler, librsvg, pypdf, Node.js, ffmpeg and Chrome; `.github/workflows/intro.yml` has the packages for Ubuntu, and builds the film on GitHub whenever this folder changes (artifact "intro").

The page plays the copy of `intro-20.mp4` on the branch `assets-only`, as `media/intro.mp4` (the other cuts and the earlier versions are there too, in `intro-cuts/`): put a new film there and move the lock, as [`../README.md`](../README.md) says.
