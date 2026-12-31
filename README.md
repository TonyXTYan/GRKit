# assets-only

Storage only: the pictures and clips of https://tonyxtyan.github.io/GRKit/, kept off the source branches so that they stay small. This branch has its own root and shares no history with them, so it can't be merged by accident. Every file sits at the path it is served at: `media/warp-trip.mp4` here is https://tonyxtyan.github.io/GRKit/media/warp-trip.mp4 on the site.

Nothing here runs: it has no workflows, so a push to it starts no build and changes nothing on the live site.

A source branch pins one commit of this one in its `assets-only.lock`. The Pages build checks out exactly that commit and copies its `media/` folder into the site, and fails if the page names a file under `media/` that isn't there. So the page and its pictures always change together.

To add or replace a picture, commit it here under `media/`, then point `assets-only.lock` at the new commit in the same change that edits the page. `site/README.md` on the source branches has the steps.

`screenshots/labs/` has pictures of the site's three labs as WebKit, the engine of Safari, drew them on Linux on 25 December 2026. They are for looking at, and the build copies only `media/`, so they are not on the site.

`intro-cuts/` keeps the versions of the front page's intro that the page doesn't play, in the order they were made: a storybook one, the first in thin lines, one with two ways through, one with formulas, and a slower one in its cuts of 40, 30, 20 and 15 seconds. The page plays the one after these, with ants that walk, in its cut of 20 seconds: `media/intro.mp4`. `site/intro/` on the source branches makes that one. The build doesn't copy this folder either.

`films/earth-wave.mp4` is GW170814 on its way past the Earth, made by `labs/tools/earth_film.mjs` on the source branches. Coastlines: Natural Earth, public domain. `screenshots/labs/wave*.png` are drawn by the same script's renderer, not by a browser. The build copies neither.

`media/stellar/` has the saved runs that the stellar collision lab plays, 38 MB, with their checksums and a README of their own. `media/labs/stellar.*` is made from them by `labs/stellar/tools/thumb.mjs`.

Only add commits to this branch. Don't force-push or rewrite it: the commits that were pinned in the past have to stay reachable, or an old page can't be rebuilt.

`warp-*` and `white-hole*` are made by `tools/exotic/media.py`, `kerr-*` by `site/render.sh`, `merger.*` by `site/render-merger.sh`. MIT licence, but for what the page credits to others: the sky in `camera-path.*` and the simulation data behind `merger.*`.
