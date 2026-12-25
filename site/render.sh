#!/bin/sh
# Re-renders the Kerr pictures on the GRKit site (site/media/kerr-*). Needs ffmpeg.
# Run from the repository root: sh site/render.sh
# Units: M = 1 (radii in GM/c²). Spin a = 0.9 throughout; disc from the ISCO (2.32) to 20, peak 10 000 K.
set -eu
cargo build -q --release --locked -p grkit-render
R=target/release/grkit-render
T=$(mktemp -d)
M=site/media; mkdir -p "$M"  # ignored by git: copy to the branch assets-only (site/README.md)

# Disc seen from r = 60, 80° from the spin axis: blackbody colour and the g map.
$R kerr 0.9 60 80 1280 720 "$T/x.bin" --fov=35 --ss=2 --disc=isco,20 --shade=blackbody \
  --ppm="$T/disc.ppm" --gppm="$T/disc-g.ppm"
# Camera at r = 12 in the equatorial plane, moving at 0.5c along φ relative to the ZAMO.
$R kerr 0.9 12 90 1280 720 "$T/x.bin" --fov=90 --ss=2 --beta=0,0,0.5 --shade=blackbody \
  --ppm="$T/moving.ppm" --gppm="$T/moving-g.ppm"
for f in disc disc-g moving moving-g; do ffmpeg -loglevel error -y -i "$T/$f.ppm" -q:v 3 "$M/kerr-$f.jpg"; done

# Tilt: 5° to 89° from the spin axis and back. Speed: 0 to 0.9c and back.
mkdir -p "$T/tilt" "$T/speed"
i=0
while [ $i -le 89 ]; do
  n=$(printf %03d $i)
  th=$(awk "BEGIN{print 5+84*$i/89}")
  b=$(awk "BEGIN{print 0.9*$i/89}")
  $R kerr 0.9 60 "$th" 960 540 "$T/x.bin" --fov=35 --disc=isco,20 --shade=blackbody --ppm="$T/tilt/f$n.ppm" >/dev/null
  $R kerr 0.9 12 90 960 540 "$T/x.bin" --fov=90 --beta=0,0,"$b" --shade=blackbody --ppm="$T/speed/f$n.ppm" >/dev/null
  i=$((i + 1))
done
for d in tilt speed; do
  ffmpeg -loglevel error -y -framerate 24 -i "$T/$d/f%03d.ppm" \
    -filter_complex "[0]split[a][b];[b]reverse[r];[a][r]concat=n=2:v=1,format=yuv420p" \
    -an -c:v libx264 -preset slow -crf 28 -movflags +faststart "$M/kerr-$d.mp4"
  ffmpeg -loglevel error -y -i "$T/$d/f045.ppm" -q:v 4 "$M/kerr-$d.jpg"
done
rm -r "$T"
