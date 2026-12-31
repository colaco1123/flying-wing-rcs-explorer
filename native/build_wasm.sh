#!/bin/sh
# Build po.wasm (freestanding, no libc) next to index.html.
# Usage: native/build_wasm.sh [output path]   (CLANG and WASM_LD may be overridden)
set -eu
here=$(cd "$(dirname "$0")" && pwd)
out=${1:-"$here/../po.wasm"}
CLANG=${CLANG:-clang++}
if command -v clang++-18 >/dev/null 2>&1 && [ "$CLANG" = clang++ ]; then CLANG=clang++-18; fi
ldflag=""
if [ -n "${WASM_LD:-}" ]; then ldflag="-fuse-ld=$WASM_LD"; fi
exports="po_tri_ft po_mesh_index po_poly_ft po_plate_rcs po_plate_sweep po_sweep3d po_facet_field"
exp=""
for e in $exports; do exp="$exp -Wl,--export=$e"; done
# shellcheck disable=SC2086
"$CLANG" --target=wasm32 -std=c++17 -O3 -ffreestanding -nostdlib -fno-exceptions -fno-rtti \
  -ffp-contract=off -fno-builtin -fvisibility=hidden \
  -I"$here/include" \
  -Wl,--no-entry $exp -Wl,--strip-all -Wl,-z,stack-size=65536 $ldflag \
  "$here/src/po_rcs.cpp" "$here/src/wasm_api.cpp" -o "$out"
echo "wrote $out ($(wc -c < "$out") bytes)"
