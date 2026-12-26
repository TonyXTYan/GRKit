# The intro on the front page: an apple, two ants and a way through

26 December 2026. Pull requests [27](https://github.com/TonyXTYan/GRKit/pull/27) and [31](https://github.com/TonyXTYan/GRKit/pull/31) into `claude/dev`, which publishes the page.

- **Built:** a silent film of 20 seconds, drawn as a TeXCast deck in `site/intro/`, and "Play with it", the same picture live on a canvas. `apple.js` draws any moment from its time alone, so the film and the live version cannot drift apart.
- **Checked:** the ants' paths are geodesics integrated on the apple as drawn. `site/intro/check.mjs` holds the claims, for the film's start and for the corners of the range that a visitor may choose.
- **Dropped:** a storybook version (pull request 24). It and the longer and shorter cuts are on `assets-only`, in `intro-cuts/`.
- **Not tried:** Safari itself, a real phone.
