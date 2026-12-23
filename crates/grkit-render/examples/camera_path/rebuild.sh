#!/usr/bin/env bash
# Run from a GRKit checkout. All downloads and render products stay in the work directory.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$src/../../../.." && pwd)
stage=${1:-all}
mkdir -p "${2:-$root/target/camera-path}"
cd "${2:-$root/target/camera-path}"
export ANGLE=-0.67 TILT=0.38 ROLL=0.4 BG=0.5 LIGHT=0.031 OPACITY=0.092
export EPOCH=495 EARLY=309

simulate() {
    local rev=5756e631ad52016aa6b8a27995c7cd955963a145
    mkdir athena-main sim
    curl -fLsS "https://codeload.github.com/PrincetonUniversity/athena/tar.gz/$rev" -o athena-source.tar.gz
    echo '2981823ce93e24a168ce99284244834fcf69ef8b4f4bfed1b6cbce11d39c4f33  athena-source.tar.gz' | sha256sum -c -
    tar -xf athena-source.tar.gz --strip-components=1 -C athena-main
    patch athena-main/src/pgen/gr_torus.cpp < "$src/seed.patch"
    (
        cd athena-main
        python3 configure.py -g -b --prob gr_torus --coord=kerr-schild --flux hlle --nghost 3 -omp --cflag='-march=native'
        make -j4
    )
    (cd sim && ../athena-main/bin/athena -i "$src/fm.in" > ../evolution.log)
}

prepare() {
    # Milky Way panorama by Axel Mellinger, University of Potsdam, via Stellarium.
    curl -fLsS https://raw.githubusercontent.com/Stellarium/stellarium/c13f4e136ecb612c7ba4ecf06a7f57fa1c6d50bf/textures/milkyway.png -o milkyway.png
    echo '95ca887ae2fd6811a202f83bccb1376819957d074eed92e4df17f9cbea83df97  milkyway.png' | sha256sum -c -
    convert milkyway.png -depth 8 rgb:sky.raw
    python3 "$src/pack.py" 217
}

build() {
    node "$src/flight.mjs" > path.txt
    (cd "$root" && cargo rustc --locked --release --target-dir "$root/target" -p grkit-render --example camera_path -- -C target-cpu=native)
}
renderer="$root/target/release/examples/camera_path"

check() {
    "$renderer" fields
    "$renderer" 1024 path.txt check _ 0.036 > errors.txt
    awk '{if ($3 !~ /^[0-9]+([.][0-9]+)?$/) exit 1; if ($3>m) m=$3} END {print NR,"rays, maximum vector difference",m; if (NR!=172800 || m>0.0001) exit 1}' errors.txt
    sed -n '1p;8p;22p;32p;33p;34p;49p;96p;144p;193p;240p;255p;256p;257p;276p;288p' path.txt > sample.txt
    "$renderer" 384 sample.txt clock _ 0.036 > clock.txt
    python3 "$src/validate.py"
}

render() {
    mkdir -p late early
    "$renderer" 1024 path.txt late early 0.036
}

encode() {
    "${PYTHON_ART:-python3}" "$src/panel.py"
    local blend="scale=out_color_matrix=bt709,format=yuv444p,tpad=start_mode=clone:start=1:stop_mode=clone:stop=1,tmix=frames=3:weights='1 6 1',trim=start_frame=2,setpts=PTS-STARTPTS"
    ffmpeg -loglevel error -y -framerate 24 -i 'late/%04d.ppm' -framerate 24 -i 'panel/%04d.ppm' \
        -filter_complex_threads 3 -filter_complex "[0:v]$blend[a];[1:v]scale=out_color_matrix=bt709,format=yuv444p[b];[a][b]hstack,format=yuv420p" \
        -frames:v 288 -c:v libx264 -threads 4 -preset fast -crf 14 -maxrate 6050k -bufsize 4800k \
        -colorspace bt709 -color_trc bt709 -color_primaries bt709 -pix_fmt yuv420p -an film.mp4
    test "$(ffprobe -v error -select_streams v:0 -show_entries stream=nb_frames -of csv=p=0 film.mp4)" = 288
    ffmpeg -loglevel error -y -i film.mp4 -c copy -movflags +faststart camera-path.mp4
    ffmpeg -loglevel error -y -i camera-path.mp4 -vf "select='eq(n,74)'" -frames:v 1 -q:v 2 camera-path.jpg
}

case "$stage" in
    all) simulate; prepare; build; check; render; encode ;;
    simulate|prepare|encode) "$stage" ;;
    check|render) build; "$stage" ;;
    *) echo "Usage: bash rebuild.sh [all|simulate|prepare|check|render|encode] [work directory]" >&2; exit 2 ;;
esac
