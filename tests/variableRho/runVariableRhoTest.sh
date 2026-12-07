#!/bin/bash
set -e
HERE=$(cd "${0%/*}" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
if [ -z "${WM_PROJECT_DIR:-}" ]; then
    echo "source the OpenFOAM environment first" >&2
    exit 2
fi
export PATH="$ROOT/platforms/bin:${PATH}"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"
python3 "$HERE/variableRhoReflection.py"
