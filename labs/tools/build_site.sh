#!/usr/bin/env bash
# Builds the whole site, as it stands at tonyxtyan.github.io/GRKit/, into a folder that any static host can serve. Needs Node 22, Python 3 and Rust.
#     labs/tools/build_site.sh OUT [ASSETS]
#         OUT/ is the front page, OUT/lab/<name>/ each lab, OUT/embed/<name>/ the same by itself, for a frame on another page.
#         ASSETS is a checkout of the branch assets-only at the commit in assets-only.lock. Left out, it is taken from this clone, or fetched.
# To look at it:
#     labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
out="${1:?usage: labs/tools/build_site.sh OUT [ASSETS]}"
mkdir -p "$out"
to="$(cd "$out" && pwd)"
# all of it is made apart and copied at the end, so OUT can hold an earlier build
work="$(mktemp -d)"
trap 'rm -r "$work"' EXIT
out="$work/site"
mkdir -p "$out/lab/kit" "$out/lab/parts" "$out/lab/fonts"

# the front page with its pictures and films
cp "$root/site/index.html" "$out/"
mkdir "$out/intro" && cp "$root"/site/intro/{apple,live}.js "$out/intro/"     # the intro that one can play with
assets="${2:-}"
if [[ -z "$assets" ]]; then
  assets="$work/assets"
  mkdir "$assets"
  commit="$(python3 -I "$root/tools/site_assets.py" lock)"
  git -C "$root" cat-file -e "$commit" 2> /dev/null || git -C "$root" fetch -q origin assets-only
  git -C "$root" archive "$commit" media | tar -x -C "$assets"
fi
python3 -I "$root/tools/site_assets.py" place "$assets" "$out"

# the labs: GRKit for a browser, the scripts, and a page for each
"$root/labs/tools/build_wasm.sh"
cp "$root/labs/grkit.wasm" "$root/LICENSE" "$out/lab/"
cp "$root"/labs/*.js "$out/lab/" && rm "$out"/lab/{all,slides,texcast}.js
cp "$root"/labs/kit/*.js "$out/lab/kit/"
cp "$root"/labs/fonts/* "$out/lab/fonts/"
cp "$root"/labs/parts/*.js "$out/lab/parts/"
node "$root/labs/tools/pages.mjs" "$out"
node "$root/labs/tools/slides.mjs" "$out/lab/grkit-labs.js" # all of them as one script, for a TeXCast deck
python3 -I "$root/tools/site_assets.py" check "$out"
node "$root/labs/tools/pages/lasting.mjs" "$out" # the last step: every picture, clip and font has an address that changes only with it, so a visitor fetches it once
cp -R "$out"/. "$to"/
printf 'site written to %s\n' "$to"
