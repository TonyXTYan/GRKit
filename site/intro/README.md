# The intro

Ten seconds, no words. Thin lines on a dark ground draw a head and an apple; the apple falls; its outline sweeps round into a surface; two ants walk on it, meet, open a hole and come out of a tunnel on the other side. The last picture is the first, so it can play round and round, and rest there.

It is a deck of one slide in [TeXCast](https://github.com/TonyXTYan/TeXCast), LaTeX with animations:

- `intro.tex` is the slide. Its five steps are the beats of the story, with their lengths in seconds.
- `apple.js` draws the picture for any time `t`, as SVG, with a small camera of its own for the surface. TeXCast plays it in the browser and films it, and sets a still for each step in the PDF, which makes the PDF the storyboard.
- `check.mjs` checks what the picture claims.

The look, lines that draw themselves and one figure turning into the next, follows the animations that [Manim](https://github.com/ManimCommunity/manim) makes. The drawing is original.

## What is computed

- **The fall** has one constant acceleration, so the outlines that the apple leaves at equal times are 1 : 3 : 5 : 7 apart. The bounce keeps the same acceleration until the picture slows down.
- **The ants' paths are geodesics of the drawn apple**, a surface of revolution, integrated from its shape. The two set off side by side and parallel, each straight ahead, and the curvature alone closes the gap between them (the dashed line). `check.mjs` holds the paths to Clairaut's relation, and checks separately that they bend only along the surface's normal.
- **The tunnel** is shorter than the shortest way round (1.94 radii against 2.30, middle to middle of the mouths). The white dot takes that way at the ants' speed, and is later. The tunnel is as wide along its length as Ellis's wormhole, r² = b² + k²l².

It is a picture all the same: a hole through an apple is a short cut through the space around the surface, which a wormhole doesn't need.

## Building it

    site/intro/build.sh /tmp/intro

This writes `intro.mp4`, its poster `intro.jpg`, the storyboard `intro.pdf`, and `intro.html`, which plays by itself in a browser (press the right arrow for each beat). It fetches TeXCast at a fixed commit. It needs LuaLaTeX with Beamer, latexmk, Poppler, librsvg, pypdf, Node.js, ffmpeg and Chrome; `.github/workflows/intro.yml` has the packages for Ubuntu, and builds the film on GitHub whenever this folder changes (artifact "intro").

The page plays the copy on the branch `assets-only`: put a new film there and move the lock, as [`../README.md`](../README.md) says.
