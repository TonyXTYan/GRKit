#!/bin/sh
# Puts the site together in DIR, as the Pages workflow publishes it: sh site/stage.sh DIR
# The page and the older media are in site/. The rest is kept out of the source's history: site/assets.txt names the repository,
# branch and commit whose folder site/ holds it. Fails if a file is on both sides, or if the page names one that is on neither.
set -eu
cd "$(dirname "$0")/.."
out=${1:?where to}
key() { sed -n "s/^$1 //p" site/assets.txt; }
repository=$(key repository) branch=$(key branch) commit=$(key commit)
mkdir -p "$out"
[ -z "$(ls -A "$out")" ] || { echo "$out is not empty" >&2; exit 1; }
cp -R site/index.html site/media "$out/"
# The commit is what counts. Depth 1 and no branch of its own, so nothing of it stays in this clone's history.
git cat-file -e "$commit^{commit}" 2>/dev/null || git fetch --quiet --no-tags --depth 1 "$repository" "$commit" ||
  { echo "no commit $commit in $repository (branch $branch)" >&2; exit 1; }
for f in $(git ls-tree --name-only "$commit:site"); do
  [ ! -e "$out/media/$f" ] || { echo "media/$f is on both sides" >&2; exit 1; }
  git show "$commit:site/$f" > "$out/media/$f"
done
grep -oE 'media/[A-Za-z0-9._-]+' "$out/index.html" | sort -u | while read -r f; do
  [ -s "$out/$f" ] || { echo "the page names $f, which is on neither side" >&2; exit 1; }
done
touch "$out/.nojekyll"
