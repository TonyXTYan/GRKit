# The Pages site

`index.html` is the front page. The labs that it leads to are in `labs/` ([docs/labs.md](../docs/labs.md)), and `labs/tools/build_site.sh` puts all of it together. The mark `<!-- labs -->` is where their cards go. The film beside the title is made in [`intro/`](intro/README.md). Its pictures and clips are not on the source branches: they live on the branch [`assets-only`](https://github.com/TonyXTYan/GRKit/tree/assets-only), which has its own root, so it can't be merged by accident. `assets-only.lock` pins one commit of it. `.github/workflows/pages.yml` checks out exactly that commit, copies its `media/` into the site and fails if the page names a file that isn't there. A push to `assets-only` changes nothing live until the lock points at it.

To add or replace a picture:

    git fetch origin assets-only
    git worktree add ../grkit-assets assets-only         # once; later git -C ../grkit-assets pull
    cp new-picture.jpg ../grkit-assets/media/
    git -C ../grkit-assets add media/new-picture.jpg
    git -C ../grkit-assets commit -m "New picture for the site"
    git -C ../grkit-assets push origin assets-only
    git -C ../grkit-assets rev-parse HEAD > assets-only.lock
    # edit site/index.html, then commit it together with assets-only.lock

Only add commits to `assets-only`; never force-push or rewrite it, because older pins must stay reachable.

The native Markdown projection is described in the [documentation build guide](../docs/native-documentation.md). To see the whole site: `labs/tools/build_site.sh /tmp/grkit-site --shared-docs && python3 -m http.server -d /tmp/grkit-site`. For the front page alone, without the labs, put a copy of the pictures in place (git ignores it) and open `site/index.html`:

    git fetch origin assets-only
    git archive "$(cat assets-only.lock)" media | tar -x -C site

`render.sh` and `render-merger.sh` write their pictures to `site/media/`, from where they are copied to `assets-only`.
