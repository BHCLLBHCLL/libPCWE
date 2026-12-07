#!/bin/bash
# Impedance-tube check for pcweImpedance (not part of the fast suite).
# Usage: ./runImpedanceTest.sh [f] [Z/Z0] [tol]
set -e
HERE=$(cd "${0%/*}" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
if [ -z "${WM_PROJECT_DIR:-}" ]; then
    echo "source the OpenFOAM environment first" >&2
    exit 2
fi
export PATH="$ROOT/platforms/bin:${PATH}"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"
python3 "$HERE/checkImpedance.py" "${1:-500}" "${2:-1.0}" "${3:-0.01}"
