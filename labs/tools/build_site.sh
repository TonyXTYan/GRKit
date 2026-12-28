#!/usr/bin/env bash
# Builds the whole site, as it stands at tonyxtyan.github.io/GRKit/, into a folder that any static host can serve. Needs Node 22, Python 3 and Rust.
#     labs/tools/build_site.sh OUT [ASSETS] [--shared-docs]
#         OUT/ is the front page, OUT/lab/<name>/ each lab, OUT/embed/<name>/ the same by itself, for a frame on another page.
#         ASSETS is a checkout of the branch assets-only at the commit in assets-only.lock. Left out, it is taken from this clone, or fetched.
# To look at it:
#     labs/tools/build_site.sh /tmp/grkit-site && python3 -m http.server -d /tmp/grkit-site
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
out="${1:?usage: labs/tools/build_site.sh OUT [ASSETS] [--shared-docs]}"
shift
shared_docs=false
assets=""
for arg in "$@"; do
  if [[ "$arg" == --shared-docs ]]; then shared_docs=true
  elif [[ -z "$assets" ]]; then assets="$arg"
  else printf 'unexpected argument: %s\n' "$arg" >&2; exit 2
  fi
done
if [[ "$shared_docs" == true && -d "$out" && -n "$(find "$out" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
  printf 'shared docs requires a fresh or empty OUT; existing files are not removed\n' >&2
  exit 2
fi
if [[ "$shared_docs" == false && -f "$out/docs/agent-index.json" ]]; then
  printf 'OUT contains generated shared docs; choose a fresh output to avoid stale documentation\n' >&2
  exit 2
fi
mkdir -p "$out"
to="$(cd "$out" && pwd)"
# all of it is made apart and copied at the end; shared-docs requires a clean output
work="$(mktemp -d)"
trap 'rm -r "$work"' EXIT
out="$work/site"
mkdir -p "$out/lab/kit" "$out/lab/parts"
node "$root/labs/tools/check_shared_ui.mjs"

# the front page with its pictures and films
cp "$root/site/"{index.html,front.css,previews.js} "$out/"
mkdir "$out/intro" && cp "$root"/site/intro/{apple,live}.js "$out/intro/"     # the intro that one can play with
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
cp "$root"/labs/*.js "$out/lab/" && rm "$out/lab/all.js"
cp "$root"/labs/kit/*.js "$out/lab/kit/"
cp "$root"/labs/parts/*.js "$out/lab/parts/"
if [[ "$shared_docs" == true ]]; then
  node "$root/labs/tools/pages.mjs" "$out" --shared-docs
else
  node "$root/labs/tools/pages.mjs" "$out"
fi
python3 -I "$root/tools/site_assets.py" check "$out"
if [[ "$shared_docs" == true ]]; then
  python3 -I "$root/tools/build_docs_shared.py" "$out/docs"
  python3 -I "$root/tools/site-doc-nav.py" "$out" GRKit "$root/labs/shared-ui/vendor/site-nav.mjs"
  python3 -I "$root/tools/build_docs_shared.py" --check-native "$out"
fi
node "$root/labs/tests/unified-release.mjs" "$out"
cp -R "$out"/. "$to"/
printf 'site written to %s\n' "$to"
