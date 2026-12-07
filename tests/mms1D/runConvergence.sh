#!/bin/bash
# Space-time refinement study for the full convective PCWE operator.
# Runs N = 150/300/600 with dt = 0.3*dx for both flow formulations and
# checks the observed order (expected ~2).
set -e
HERE=$(cd "${0%/*}" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
export PATH="$ROOT/platforms/bin:$PATH"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"

W=$(mktemp -d /tmp/pcwe_mms.XXXXXX)
trap 'rm -rf "$W"' EXIT

printf '%-6s %-16s %-12s %-10s\n' N formulation L2 order
for FORM in standard withDivergence
do
    prev=""
    for N in 150 300 600
    do
        D="$W/${FORM}_${N}"
        cp -r "$HERE" "$D"
        cd "$D"
        rm -rf 0 postProcessing log.*
        sed -i "s/([0-9]\+ 1 1)/($N 1 1)/" system/blockMeshDict
        sed -i "s/^flowFormulation .*/flowFormulation $FORM;/" constant/pcweProperties
        DT=$(python3 -c "print(0.3*3.0/$N)")
        sed -i "s/^deltaT .*/deltaT          $DT;/" system/controlDict
        blockMesh > log.blockMesh 2>&1
        python3 makeFields.py "$N"
        pcweFoam > log.pcweFoam 2>&1
        L2=$(tail -1 postProcessing/verification/error.dat | awk '{print $2}')
        if [ -n "$prev" ]; then
            ORD=$(python3 -c "import math;print('%.2f'%math.log($prev/$L2)/math.log(2))")
        else
            ORD="-"
        fi
        printf '%-6s %-16s %-12.4e %-10s\n' "$N" "$FORM" "$L2" "$ORD"
        prev=$L2
        cd "$HERE"
    done
done
