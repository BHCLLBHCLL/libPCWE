#!/bin/bash
# Thin-layer split-field PML reflection check (not part of the fast suite).
# Usage: ./runPmlTest.sh [f] [L] [sigmaMax] [Rmax]
set -e
HERE=$(cd "${0%/*}" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
if [ -z "${WM_PROJECT_DIR:-}" ]; then
    echo "source the OpenFOAM environment first" >&2
    exit 2
fi
export PATH="$ROOT/platforms/bin:${PATH}"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"
python3 "$HERE/checkReflection.py" "${1:-2000}" "${2:-0.15}" "${3:-20000}" "${4:-0.05}"
