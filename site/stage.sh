#!/bin/sh
# Puts the site together in DIR, as the Pages workflow publishes it: sh site/stage.sh DIR
# The page and the older media are in site/. The rest is on the branch `assets`, which shares no history with the source: its
# folder site/ is fetched at the commit in site/assets.txt. Fails if a file is on both sides, or if the page names one that is on neither.
set -eu
cd "$(dirname "$0")/.."
out=${1:?where to}
pin=$(cat site/assets.txt)
mkdir -p "$out"
[ -z "$(ls -A "$out")" ] || { echo "$out is not empty" >&2; exit 1; }
cp -R site/index.html site/media "$out/"
git cat-file -e "$pin^{commit}" 2>/dev/null || git fetch --quiet --no-tags --depth 1 origin "$pin"
for f in $(git ls-tree --name-only "$pin:site"); do
  [ ! -e "$out/media/$f" ] || { echo "media/$f is on both branches" >&2; exit 1; }
  git show "$pin:site/$f" > "$out/media/$f"
done
grep -oE 'media/[A-Za-z0-9._-]+' "$out/index.html" | sort -u | while read -r f; do
  [ -s "$out/$f" ] || { echo "the page names $f, which is on neither branch" >&2; exit 1; }
done
touch "$out/.nojekyll"
