#!/usr/bin/env bash
# Builds the intro of the front page from this folder: the film, and its poster.
#     site/intro/build.sh OUT        writes OUT/intro.mp4, OUT/intro.jpg (its first picture, and its last) and the shorter cuts, OUT/intro-30.mp4, -20 and -15
# Needs LuaLaTeX and Beamer, Poppler, librsvg, Node.js, ffmpeg and Chrome (README.md). TeXCast is taken from GitHub at the commit below, or
# from the folder that TEXCAST names.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${1:?usage: site/intro/build.sh OUT}"
mkdir -p "$out"
work="$(mktemp -d)"
trap 'rm -rf "${work:?}"' EXIT
if [[ -z "${TEXCAST:-}" ]]; then
  TEXCAST="$work/texcast"
  git init -q "$TEXCAST"
  git -C "$TEXCAST" fetch -q --depth 1 https://github.com/TonyXTYan/TeXCast.git b253f0e6ea4f94a457e3460a4bcb55aa1086287d
  git -C "$TEXCAST" checkout -q FETCH_HEAD
fi

node "$here/check.mjs"
# the storyboard (intro.pdf), the deck that plays (intro.html) and its film, with bits to spare for the encoding below
"$TEXCAST/tools/texcast" -m slides -S -A mov,width=1280,fps=30,hold=0 -o "$work/build" "$here/intro.tex"
cp "$work/build/intro.pdf" "$work/build/intro.html" "$out/"
ground="drawbox=y=ih-2:h=2:color=0x07080c:t=fill"      # the filmed page shows a light line under the slide, and the film has no edge on ours
encode() { ffmpeg -hide_banner -loglevel error -y -i "$work/build/intro.mov" -an -vf "$1" -c:v libx264 -preset veryslow -crf 28 -tune animation -refs 4 -level 4.0 -pix_fmt yuv420p -movflags +faststart "$out/$2"; }
encode "$ground" intro.mp4
for cut in 30 20 15; do encode "setpts='$(node "$here/pace.mjs" "$cut")',fps=30,$ground" "intro-$cut.mp4"; done
ffmpeg -hide_banner -loglevel error -y -i "$work/build/intro.mov" -vf "$ground" -frames:v 1 -q:v 3 "$out/intro.jpg"
ls -l "$out"
