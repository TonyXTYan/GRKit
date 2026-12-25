#!/usr/bin/env bash
# Compiles GRKit for a browser, crates/grkit-web, into labs/grkit.wasm or the file that is named. git ignores it: the site's build makes its own.
#     labs/tools/build_wasm.sh [OUT]
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
out="${1:-$root/labs/grkit.wasm}"
cd "$root"
# without the names of functions, which are half of the file
RUSTFLAGS="${RUSTFLAGS:-} -C strip=symbols" cargo build -q -p grkit-web --lib --target wasm32-unknown-unknown --release --locked
cp "${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/grkit_web.wasm" "$out"
