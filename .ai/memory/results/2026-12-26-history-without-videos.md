# History rewritten without the videos

Date: 26 Dec 2026. Status: done. Tony asked for it ("ok to rewrite history to shrink git sizes").

- `site/media/` was taken out of every commit of every branch but `assets-only` and `assets`. A clone of `claude/dev` alone goes from about
  15 MB to under 4 MB. A plain clone hardly shrinks (23.4 to about 22 MB), because it also fetches `assets-only`, where the pictures and clips now live.
- Files, authors, dates and messages of every commit are otherwise the same. 34 branches changed, `main` and `claude/dev` among them.
- Commits from 18 December on have new ids. Those named in this repository's notes were updated: 6e20781 is 4479c85, 63820fb is d501a71,
  2bb793a is c39e78f, 9c9fae3 is c4eee68 and 29e0c4e is 714a5e3. Pull requests before 17 still name old ids.
- **Never merge or push from a clone made before this.** It would bring the old history, videos included, back. Make a fresh clone, and move
  unpushed work over with `git format-patch` and `git am`.
