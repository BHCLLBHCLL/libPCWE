#!/bin/sh
#------------------------------------------------------------------------------
# pulse1D convergence study (PCWE_DEV.md V2: spatial convergence order)
#
# Runs three mesh levels (dx, dx/2, dx/4) with the acoustic CFL fixed at
# 0.4 (deltaT proportional to dx) and extracts the relative L2 error of
# psi against the d'Alembert solution at t = 0.25 s.  The fitted
# log-log slope is the observed order of accuracy (target: 1.9 - 2.1).
#------------------------------------------------------------------------------
cd "${0%/*}" || exit 1

export PATH="$PWD/../../platforms/bin:$PATH"
export LD_LIBRARY_PATH="$PWD/../../platforms/lib:$LD_LIBRARY_PATH"

RESULTS=conv_results.txt
rm -f "$RESULTS"
touch "$RESULTS"

run_level()
{
    local NX=$1
    local DT=$2
    local DIR="conv_$NX"
    rm -rf "$DIR" && mkdir -p "$DIR"
    cp -r 0 constant system "$DIR/"
    rm -f "$DIR"/0/Cx "$DIR"/0/Cy "$DIR"/0/Cz "$DIR"/0/C
    sed -i "s/(600 1 1)/($NX 1 1)/" "$DIR/system/blockMeshDict"
    sed -i "s/deltaT          0.002;/deltaT          $DT;/" "$DIR/system/controlDict"
    sed -i "s/endTime         3.0;/endTime         0.5;/" "$DIR/system/controlDict"
    (cd "$DIR" && blockMesh > log.blockMesh 2>&1 && pcweFoam > log.pcweFoam 2>&1)
    python3 - "$DIR" "$NX" "$RESULTS" <<'PYEOF'
import sys
import numpy as np

case, nx, outfile = sys.argv[1], int(sys.argv[2]), sys.argv[3]
T = 0.25

def read(path):
    txt = open(path).read()
    i = txt.find('internalField'); j = txt.find('nonuniform', i)
    p = txt.find('(', j); c = txt.find(')', p)
    return np.array([float(x) for x in txt[p+1:c].split()])

x = read(f"{case}/{T}/Cx")
psi = read(f"{case}/{T}/psia")
exact = 0.5*(np.exp(-((x-1-1*T)**2)/(2*0.05**2))
            + np.exp(-((x-1+1*T)**2)/(2*0.05**2)))
l2 = np.sqrt(np.mean((psi-exact)**2))/np.max(np.abs(exact))
with open(outfile, "a") as f:
    f.write(f"{nx} {3.0/nx} {l2:.8e}\n")
print(f"nx={nx}: L2 = {l2:.6e}")
PYEOF
}

echo "pulse1D convergence study (CFL ~ 0.4, t = 0.25 s)"
run_level 375  0.0025  # dx = 8 mm
run_level 600  0.002   # dx =  5 mm
run_level 1200 0.001   # dx = 2.5 mm

echo ""
python3 - "$RESULTS" <<'PYEOF'
import sys
import numpy as np

rows = [list(map(float, l.split())) for l in open(sys.argv[1]) if l.strip()]
rows = np.array(rows)

print(f"{'nx':>6} {'dx [m]':>10} {'L2_rel':>12}")
for nx, dx, l2 in rows:
    print(f"{int(nx):6d} {dx:10.5f} {l2:12.4e}")

logx = np.log(rows[:, 1])
logy = np.log(rows[:, 2])
slope = np.polyfit(logx, logy, 1)[0]
print(f"\nObserved spatial convergence order: {slope:.2f} (target 1.9 - 2.1)")
ok = 1.9 <= slope <= 2.1
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
PYEOF
