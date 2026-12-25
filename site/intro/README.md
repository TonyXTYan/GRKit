# The intro

Nine seconds, no words: an apple falls on a head, two ants walk its surface, cut their way in and come out on the other side, where the orchard is again, before the apple fell. The last picture is the first, so it can play round and round.

It is a deck of one slide in [TeXCast](https://github.com/TonyXTYan/TeXCast), LaTeX with animations:

- `intro.tex` is the slide. Its five steps are the beats of the story, with their lengths in seconds.
- `apple.js` draws the picture for any time `t`, as SVG. TeXCast plays it in the browser and films it, and sets a still for each step in the PDF, which makes the PDF the storyboard.
- `check.mjs` checks what the picture claims.

## What is computed

- **The ants' paths are geodesics of the drawn apple**, a surface of revolution, integrated from its shape. The two set off side by side and parallel, each straight ahead, and the curvature alone brings them together. `check.mjs` holds the paths to Clairaut's relation, and checks separately that they bend only along the surface's normal.
- **The tunnel** is shorter than the shortest way round (1.95 radii against 2.30, found by setting off in every direction), and as wide along its length as Ellis's wormhole, r² = b² + k²l².
- **The apple** falls and bounces with one constant acceleration, until the picture slows down.

It is a cartoon all the same: a hole through an apple is a short cut through the space around the surface, and what the far mouth shows is a joke about time.

## Building it

    site/intro/build.sh /tmp/intro

This writes `intro.mp4`, its poster `intro.jpg`, the still `intro-still.jpg` for people who asked their system for less motion, the storyboard `intro.pdf`, and `intro.html`, which plays by itself in a browser (press the right arrow for each beat). It fetches TeXCast at a fixed commit. It needs LuaLaTeX with Beamer, latexmk, Poppler, librsvg, pypdf, Node.js, ffmpeg and Chrome; `.github/workflows/intro.yml` has the packages for Ubuntu, and builds the film on GitHub whenever this folder changes (artifact "intro").

The page plays the copy on the branch `assets-only`: put a new film there and move the lock, as [`../README.md`](../README.md) says.
