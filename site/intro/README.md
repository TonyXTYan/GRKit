# The intro

Seventeen seconds, and one word at the end. Thin lines on a dark ground draw a head and an apple; the apple falls; its outline sweeps round into a surface; two ants walk on it and meet. A hole opens. One ant takes the tunnel and the other walks round, and they meet again on the other side. The name draws itself. The last picture is the first, so it can play round and round, and rest there.

It is a deck of one slide in [TeXCast](https://github.com/TonyXTYan/TeXCast), LaTeX with animations:

- `intro.tex` is the slide. Its six steps are the beats of the story, with their lengths in seconds.
- `apple.js` draws the picture for any time `t`, as SVG, with a small camera of its own for the surface. TeXCast plays it in the browser and films it, and sets a still for each step in the PDF, which makes the PDF the storyboard.
- `check.mjs` checks what the picture claims.

The look, lines that draw themselves and one figure turning into the next, follows the animations that [Manim](https://github.com/ManimCommunity/manim) makes. The drawing is original.

## What is computed

- **The fall** has one constant acceleration, so the outlines that the apple leaves at equal times are 1 : 3 : 5 : 7 apart. The bounce keeps the same acceleration until the picture slows down.
- **The ants' paths are geodesics of the drawn apple**, a surface of revolution, integrated from its shape. The two set off side by side and parallel, each straight ahead, and the curvature alone closes the gap between them (the dashed line). `check.mjs` holds the paths to Clairaut's relation, and checks separately that they bend only along the surface's normal.
- **One through, one round.** The ant outside follows a geodesic too, from where the two stood to the far mouth: 2.97 radii. The one in the tunnel goes 1.99. Both walk at one speed, so the first is out before the other is there and goes to meet it, and the place where they meet follows from the two lengths. The tunnel is also shorter than the shortest way round between its mouths, found by setting off in every direction, and as wide along its length as Ellis's wormhole, r² = b² + k²l².

It is a picture all the same: a hole through an apple is a short cut through the space around the surface, which a wormhole doesn't need.

The name is set in LaTeX's Computer Modern: the letters' outlines in `apple.js` are those that `pdflatex` and `pdftocairo -svg` give for it.

## Building it

    site/intro/build.sh /tmp/intro

This writes `intro.mp4`, its poster `intro.jpg`, the storyboard `intro.pdf`, and `intro.html`, which plays by itself in a browser (press the right arrow for each beat). It fetches TeXCast at a fixed commit. It needs LuaLaTeX with Beamer, latexmk, Poppler, librsvg, pypdf, Node.js, ffmpeg and Chrome; `.github/workflows/intro.yml` has the packages for Ubuntu, and builds the film on GitHub whenever this folder changes (artifact "intro").

The page plays the copy on the branch `assets-only`: put a new film there and move the lock, as [`../README.md`](../README.md) says.
