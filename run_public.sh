#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

case "${1:-}" in
    baseline) binary="${VILLA_STOCK_BIN:?set VILLA_STOCK_BIN to the absolute path of the stock grower}"; config=base.json ;;
    baseline-ct-guided) binary="${VILLA_STOCK_BIN:?set VILLA_STOCK_BIN to the absolute path of the stock grower}"; config=ct-guided.json ;;
    patched) binary="${VILLA_PATCHED_BIN:?set VILLA_PATCHED_BIN to the absolute path of the patched grower}"; config=base.json ;;
    disabled) binary="${VILLA_PATCHED_BIN:?set VILLA_PATCHED_BIN to the absolute path of the patched grower}"; config=disabled.json ;;
    guided) binary="${VILLA_PATCHED_BIN:?set VILLA_PATCHED_BIN to the absolute path of the patched grower}"; config=guided.json ;;
    ct-guided) binary="${VILLA_PATCHED_BIN:?set VILLA_PATCHED_BIN to the absolute path of the patched grower}"; config=ct-guided.json ;;
    *) echo "Usage: $0 baseline|baseline-ct-guided|patched|disabled|guided|ct-guided" >&2; exit 2 ;;
esac

test -x "$binary" && test -f source-receipt.json && test -f "$config"
mkdir -p outputs logs
target="outputs/$1"
if [[ -e "$target" ]]; then
    echo "Output already exists at $target" >&2
    exit 2
fi
if [[ -n "${VILLA_OMP_RUNTIME_DIR:-}" ]]; then
    export DYLD_LIBRARY_PATH="$VILLA_OMP_RUNTIME_DIR${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
fi
exec "$binary" -v paris4-public-subset.zarr -t "$target" -p "$config" \
    --seed 1408 1408 1024 --rng-seed 2653 --segment-name "$1" > "logs/$1.log" 2>&1
