#!/bin/bash
#------------------------------------------------------------------------------
# buildFanCoupledCase.sh
#
#   Build a self-contained two-region case for pimplePcweFoam from
#     - a pimpleFoam CFD case (flow mesh, initial fields, dictionaries)
#     - a pcweFoam acoustic case (acoustic mesh, pcweProperties, fvOptions)
#
#   Usage:
#     ./buildFanCoupledCase.sh <cfdCase> <acousticCase> <targetCase> [nProcs]
#
#   Result:
#     <targetCase>/constant/polyMesh            flow mesh (CFD)
#     <targetCase>/constant/acoustic/polyMesh   acoustic mesh
#     <targetCase>/0/...                        flow fields
#     <targetCase>/0/acoustic/psia              acoustic field
#     <targetCase>/system/...                   flow dictionaries
#     <targetCase>/system/acoustic/...          acoustic dictionaries
#     <targetCase>/system/controlDict           with a pcweInSitu block
#
#   The source cases are not modified.
#------------------------------------------------------------------------------
set -e

if [ $# -lt 3 ]
then
    echo "usage: buildFanCoupledCase.sh <cfdCase> <acousticCase> <targetCase> [nProcs]"
    exit 1
fi

CFD=$1
AC=$2
TGT=$3
NP=8
if [ $# -ge 4 ]; then NP=$4; fi

CFD=$(cd "$CFD" && pwd)
AC=$(cd "$AC" && pwd)
mkdir -p "$TGT"
TGT=$(cd "$TGT" && pwd)

if [ -e "$TGT/constant/polyMesh" ]
then
    echo "Target already contains a mesh: $TGT" >&2
    echo "Remove it first (the script does not overwrite)." >&2
    exit 1
fi

# --- flow region ------------------------------------------------------------
cp -r "$CFD/0" "$TGT/0"
cp -r "$CFD/constant" "$TGT/constant"
cp -r "$CFD/system" "$TGT/system"

# --- acoustic region --------------------------------------------------------
mkdir -p "$TGT/constant/acoustic" "$TGT/0/acoustic" "$TGT/system/acoustic"
cp -r "$AC/constant/polyMesh" "$TGT/constant/acoustic/polyMesh"
cp "$AC/constant/pcweProperties" "$TGT/constant/acoustic/" 2>/dev/null || true
cp "$AC/constant/fvOptions" "$TGT/constant/acoustic/" 2>/dev/null || true
cp "$AC/0/psia" "$TGT/0/acoustic/psia" 2>/dev/null || true
for f in fvSchemes fvSolution blockMeshDict
do
    if [ -f "$AC/system/$f" ]; then cp "$AC/system/$f" "$TGT/system/acoustic/$f"; fi
done

# --- dictionaries -----------------------------------------------------------
python3 - "$TGT" "$NP" <<'PY'
import re, sys
tgt, np = sys.argv[1], sys.argv[2]

p = tgt + '/system/decomposeParDict'
s = open(p).read()
s = re.sub(r'numberOfSubdomains\s+\d+;', 'numberOfSubdomains %s;' % np, s, count=1)
open(p, 'w').write(s)

open(tgt + '/system/acoustic/decomposeParDict', 'w').write(
'''FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains %s;
method          scotch;
''' % np)

p = tgt + '/system/controlDict'
s = open(p).read()
if 'pcweInSitu' not in s:
    s = s.rstrip() + '''

pcweInSitu
{
    pField          p;
    uField          U;
    acousticRegion  acoustic;
    mapInterval     50;
}
'''
    open(p, 'w').write(s)
PY

echo "Created coupled case: $TGT  ($NP ranks)"
echo "  build : blockMesh (flow)"
echo "  run   : decomposePar ; decomposePar -region acoustic ; mpirun -np $NP pimplePcweFoam -parallel"
