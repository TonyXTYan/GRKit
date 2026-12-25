# GRKit's media

Videos and large pictures, kept out of the history of the source branches. **Never merge this branch into another, or another into it**: it shares no history with them.

- `site/` goes to `media/` on the [Pages site](https://tonyxtyan.github.io/GRKit/). `site/stage.sh` on the source branches fetches it when the site is built, at the commit named in their `site/assets.txt`.
- To add or replace a file: commit it here, push, then put the new commit's hash in `site/assets.txt` on the source branch.
- Only add commits. Rewriting this branch would break the builds that name an older one.

`warp-*` and `white-hole*` are made by `tools/exotic/media.py`. GRKit's code and these files are under the MIT licence.

A plain clone fetches this branch too. To get only the code: `git clone --single-branch https://github.com/TonyXTYan/GRKit`.
