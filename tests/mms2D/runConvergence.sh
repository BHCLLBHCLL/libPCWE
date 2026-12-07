#!/bin/bash
# 2D MMS refinement study: N = 30/60/120, dt = 0.2*dx, t = 0.1 s.
set -e
HERE=$(cd "${0%/*}" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
export PATH="$ROOT/platforms/bin:${PATH}"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"
W=$(mktemp -d /tmp/pcwe_mms2d.XXXXXX)
trap 'rm -rf "$W"' EXIT
prev=""
printf '%-6s %-12s %-10s\n' N L2 order
for N in 30 60 120
do
    D="$W/N$N"
    cp -r "$HERE" "$D"
    cd "$D"; rm -rf 0 postProcessing log.* 2>/dev/null || true
    sed -i "s/([0-9]\+ [0-9]\+ 1)/($N $N 1)/" system/blockMeshDict
    DT=$(python3 -c "print(0.2/$N)")
    sed -i "s/^deltaT .*/deltaT          $DT;/" system/controlDict
    blockMesh > log.blockMesh 2>&1
    python3 makeFields.py "$N"
    pcweFoam > log.pcweFoam 2>&1
    L2=$(tail -1 postProcessing/verification/error.dat | awk '{print $2}')
    if [ -n "$prev" ]; then
        ORD=$(awk -v a="$prev" -v b="$L2" 'BEGIN{printf "%.2f", log(a/b)/log(2)}')
    else
        ORD="-"
    fi
    printf '%-6s %-12.4e %-10s\n' "$N" "$L2" "$ORD"
    prev=$L2
    cd "$HERE"
done
