#!/bin/sh
# Re-renders the merger demo on the GRKit site (site/media/merger.*). Needs ffmpeg. About 40 minutes on 4 cores.
# Run from the repository root: sh site/render-merger.sh
set -eu
cargo build -q --release --locked -p grkit-render --example merger_movie
T=$(mktemp -d)
M=site/media; mkdir -p "$M"  # ignored by git: copy to the branch assets-only (site/README.md)
target/release/examples/merger_movie "$T" 224 126
# 20 frames per second, scaled ×2; the page's overlay assumes 20 fps.
ffmpeg -loglevel error -y -framerate 20 -i "$T/frames/f%04d.ppm" -vf scale=448:252:flags=lanczos \
  -c:v libx264 -pix_fmt yuv420p -crf 20 -movflags +faststart "$M/merger.mp4"
ffmpeg -loglevel error -y -i "$T/frames/f0180.ppm" -vf scale=448:252:flags=lanczos -q:v 3 "$M/merger.jpg"
cp "$T/merger.json" "$M/merger.json"
rm -rf "$T"
