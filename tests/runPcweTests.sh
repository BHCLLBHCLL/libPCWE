#!/bin/bash
#------------------------------------------------------------------------------
# libPCWE regression tests
#
#  T1  sponge, geometry normal  : must damp (E/E0 < 0.6)
#  T2  sponge, geometry radial  : must damp (E/E0 < 0.6)
#  T3  sponge disabled          : must conserve (E/E0 > 0.9)
#  T4  source out-of-range      : "error" must abort, "hold" must run
#
# Usage:  source $WM_PROJECT_DIR/etc/bashrc && ./tests/runPcweTests.sh
#------------------------------------------------------------------------------
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
TUT="$ROOT/tutorials/pulse1D"

if [ -z "${WM_PROJECT_DIR:-}" ]; then
    echo "ERROR: source the OpenFOAM environment first" >&2
    exit 2
fi
if [ ! -d "$TUT" ]; then
    echo "ERROR: tutorial not found: $TUT" >&2
    exit 2
fi

export PATH="$ROOT/platforms/bin:${PATH}"
export LD_LIBRARY_PATH="$ROOT/platforms/lib:${LD_LIBRARY_PATH:-}"

W=$(mktemp -d /tmp/pcwe_tests.XXXXXX) || exit 2
trap 'rm -rf "$W"' EXIT
FAIL=0

say()  { printf '%s\n' "$*"; }
pass() { printf '  PASS  %s\n' "$*"; }
fail() { printf '  FAIL  %s\n' "$*"; FAIL=$((FAIL+1)); }

# --- prepare a copy of the pulse1D tutorial --------------------------------
prepare()   # $1 = case dir
{
    cp -r "$TUT" "$1"
    find "$1" -maxdepth 1 -type d -name '[0-9]*' ! -name '0' -exec rm -rf {} + 2>/dev/null
    rm -rf "$1/postProcessing" "$1"/log.*
    python3 - "$1" <<'PY'
import re, sys
case = sys.argv[1]
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'endTime\s+[0-9.]+;', 'endTime         0.10;', s, count=1)
s = re.sub(r'writeControl\s+\w+;', 'writeControl    runTime;', s, count=1)
s = re.sub(r'writeInterval\s+[0-9.]+;', 'writeInterval   0.01;', s, count=1)
open(p, 'w').write(s)
p = case + '/constant/pcweProperties'
s = open(p).read()
s = s.replace('origin          (1 0.005 0.0005)', 'origin          (-0.2 0.005 0.0005)')
open(p, 'w').write(s)
PY
}

sponge_dict()   # $1 = file, $2 = yes|no, $3 = geometry
{
    cat > "$1" <<EOF
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvOptions;
}
sponge
{
    type            pcweSponge;
    selectionMode   all;
    active          $2;
    fields          (psia);
    geometry        $3;
    patch           left;
    thickness       0.5;
    origin          (1 0.005 0.0005);
    radius1         0.5;
    radius2         1.4;
    sigmaMax        20;
    profile         linear;
}
EOF
}

run_case()   # $1 = case dir
{
    ( cd "$1" && blockMesh >log.blockMesh 2>&1 && pcweFoam >log.pcweFoam 2>&1 )
}

last_ratio()   # $1 = case dir
{
    awk 'NR>1 {r=$5} END {print (r == "" ? "nan" : r)}' \
        "$1/postProcessing/pcweMonitor/monitor.dat" 2>/dev/null
}

# ==========================================================================
say "T1/T2/T3  sponge geometry (pulse inside the layer, 0.1 s)"
for variant in "none no normal" "normal yes normal" "radial yes radial"; do
    set -- $variant
    name=$1; active=$2; geom=$3
    c="$W/sponge_$name"
    prepare "$c"
    sponge_dict "$c/constant/fvOptions" "$active" "$geom"
    if ! run_case "$c"; then
        fail "$name: solver failed (see $c/log.pcweFoam)"
        continue
    fi
    r=$(last_ratio "$c")
    case "$name" in
        none)   awk -v r="$r" 'BEGIN{exit !(r > 0.9)}'  && pass "none   E/E0=$r (>0.9)" || fail "none   E/E0=$r (expected >0.9)" ;;
        normal) awk -v r="$r" 'BEGIN{exit !(r < 0.6)}'  && pass "normal E/E0=$r (<0.6)" || fail "normal E/E0=$r (expected <0.6, sponge inert?)" ;;
        radial) awk -v r="$r" 'BEGIN{exit !(r < 0.6)}'  && pass "radial E/E0=$r (<0.6)" || fail "radial E/E0=$r (expected <0.6)" ;;
    esac
done

# ==========================================================================
say "T4  source out-of-range guard"
c="$W/oor"
prepare "$c"
mkdir -p "$c/0.05" "$c/0.06"
for t in 0.05 0.06; do
    sed -e 's/object      psia;/object      pcweSource;/' \
        -e 's/dimensions      \[0 2 -1 0 0 0 0\];/dimensions      [0 2 -3 0 0 0 0];/' \
        "$c/0/psia" > "$c/$t/pcweSource"
done
cp "$c/0/psia" "$c/0.05/psia"
python3 - "$c" <<'PY'
import re, sys
case = sys.argv[1]
p = case + '/constant/pcweProperties'
s = open(p).read()
s = re.sub(r'source\s*\{[^}]*\}', '''source
{
    type            field;
    timeDirs        true;
    interpolation   linear;
    outOfRange      error;
}''', s, count=1)
open(p, 'w').write(s)
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'startFrom\s+\w+;', 'startFrom       startTime;\nstartTime       0.05;', s, count=1)
s = re.sub(r'startTime\s+[0-9.]+;', 'startTime       0.05;', s)
s = re.sub(r'endTime\s+[0-9.]+;', 'endTime         0.10;', s, count=1)
open(p, 'w').write(s)
PY
( cd "$c" && pcweFoam >log.oor 2>&1 )
rc=$?
if [ $rc -ne 0 ] && grep -q "exceeds the last source snapshot" "$c/log.oor"; then
    pass "error policy aborts with source-window message"
else
    fail "error policy did not abort as expected (rc=$rc)"
fi
sed -i 's/outOfRange      error;/outOfRange      hold;/' "$c/constant/pcweProperties"
( cd "$c" && pcweFoam >log.hold 2>&1 )
rc=$?
[ $rc -eq 0 ] && pass "hold policy runs to completion" || fail "hold policy failed (rc=$rc)"


# ==========================================================================
say "T5  sponge decay rate vs exp(-sigma t)"
c="$W/decay"
prepare "$c"
cat > "$c/constant/fvOptions" <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvOptions;
}
sponge
{
    type            pcweSponge;
    selectionMode   all;
    active          yes;
    fields          (psia);
    geometry        radial;
    origin          (1 0.005 0.0005);
    radius1         0.0;
    radius2         0.01;
    sigmaMax        2;
    profile         linear;
}
EOF
python3 - "$c" <<'PY'
import re, sys
case = sys.argv[1]
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'endTime\s+[0-9.]+;', 'endTime         0.50;', s, count=1)
open(p, 'w').write(s)
# keep the pulse away from the absorbing boundaries for 0.5 s
p = case + '/constant/pcweProperties'
s = open(p).read()
s = s.replace('origin          (-0.2 0.005 0.0005)', 'origin          (1 0.005 0.0005)')
open(p, 'w').write(s)
PY
if ! run_case "$c"; then
    fail "decay: solver failed"
else
    python3 - "$c" <<'PY' && pass "decay E/E0 matches exp(-sigma t) within 20%" || fail "decay E/E0 deviates > 20% from exp(-sigma t)"
import math, sys
import numpy as np
d = np.loadtxt(sys.argv[1] + '/postProcessing/pcweMonitor/monitor.dat')
t, r = d[:, 0], d[:, 4]
i = int(np.argmin(abs(t - 0.5)))
theory = math.exp(-2.0*t[i])
ratio = r[i]/theory
print("    t=%.2f  measured=%.4f  theory=%.4f  ratio=%.3f" % (t[i], r[i], theory, ratio))
sys.exit(0 if abs(ratio - 1) < 0.20 else 1)
PY
fi


# ==========================================================================
say "T6  convective correction (uniform mean flow)"
c="$W/conv"
prepare "$c"
cat > "$c/0/Ubar" <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      Ubar;
}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0.3 0 0);
boundaryField
{
    left         { type zeroGradient; }
    right        { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
python3 - "$c" <<'PY'
import re, sys
case = sys.argv[1]
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'endTime\s+[0-9.]+;', 'endTime         0.30;', s, count=1)
s = re.sub(r'writeControl\s+\w+;', 'writeControl    runTime;', s, count=1)
s = re.sub(r'writeInterval\s+[0-9.]+;', 'writeInterval   0.3;', s, count=1)
open(p, 'w').write(s)
# pulse back to the domain centre
p = case + '/constant/pcweProperties'
s = open(p).read()
s = s.replace('origin          (-0.2 0.005 0.0005)', 'origin          (1 0.005 0.0005)')
open(p, 'w').write(s)
PY
if ! run_case "$c"; then
    fail "conv: solver failed"
else
    python3 - "$c" <<'PY' && pass "conv: pulses at c0+/-u (0.790/1.390)" || fail "conv: pulse centroids wrong"
import sys
import numpy as np
lines = open(sys.argv[1] + '/0.3/psia').read().splitlines()
i = [k for k, l in enumerate(lines) if l.startswith('internalField')][0]
n = int(lines[i+1].strip())
vals = []
for l in lines[i+2:]:
    if l.strip() in ('(', ')'):
        continue
    if len(vals) == n:
        break
    vals.append(float(l))
psi = np.array(vals)
x = -0.5 + (np.arange(n) + 0.5)*0.005
w = psi**2
r = x > 1.0
l = x < 1.0
cr = (x[r]*w[r]).sum()/w[r].sum()
cl = (x[l]*w[l]).sum()/w[l].sum()
print("    centroids: right=%.4f (1.3900)  left=%.4f (0.7900)" % (cr, cl))
sys.exit(0 if abs(cr - 1.39) < 0.01 and abs(cl - 0.79) < 0.01 else 1)
PY
fi

# --- T7 full convective PCWE operator (1D MMS) -----------------------------
say "T7  full convective operator (MMS, 1D)"
MMS="$ROOT/tests/mms1D"

run_mms()   # $1=dir $2=N $3=dt $4=formulation -> L2
{
    local d="$1" n="$2" dt="$3" form="$4"
    cp -r "$MMS" "$d"
    rm -rf "$d"/0 "$d"/postProcessing "$d"/log.*
    sed -i "s/([0-9]\+ 1 1)/($n 1 1)/" "$d/system/blockMeshDict"
    sed -i "s/^deltaT .*/deltaT          $dt;/" "$d/system/controlDict"
    sed -i "s/^endTime .*/endTime         0.2;/" "$d/system/controlDict"
    sed -i "s/^flowFormulation .*/flowFormulation $form;/" "$d/constant/pcweProperties"
    ( cd "$d" && blockMesh > log.blockMesh 2>&1 && python3 makeFields.py "$n" 0.3 0.2 && pcweFoam > log.pcweFoam 2>&1 )
    tail -1 "$d/postProcessing/verification/error.dat" | awk '{print $2}'
}

E150=$(run_mms "$W/mms_150" 150 0.001 standard)
E300=$(run_mms "$W/mms_300" 300 0.0005 standard)
D150=$(run_mms "$W/mms_div_150" 150 0.001 withDivergence)

say "    MMS L2: standard ${E150} -> ${E300}; withDivergence ${D150}"
if awk "BEGIN{exit !($E300 < 0.7*$E150 && $E300 < 1e-3)}"; then
    pass "conv operator converges under refinement (${E150} -> ${E300})"
else
    fail "conv operator: no convergence (${E150} -> ${E300})"
fi
if awk "BEGIN{d=$D150-$E150; if(d<0)d=-d; exit !(d < 0.2*$E150)}"; then
    pass "withDivergence consistent with standard (divU=0.2)"
else
    fail "withDivergence mismatch (standard ${E150}, div ${D150})"
fi

# --- T8 dipole / quadrupole source construction ----------------------------
say "T8  dipole / quadrupole sources"
SRC="$ROOT/tests/sources2D"

run_src()   # $1=dir $2=type -> check output
{
    local d="$1" typ="$2"
    cp -r "$SRC" "$d"
    rm -rf "$d"/0.00* "$d"/log.*
    sed -i "s/^    type .*/    type            $typ;/" "$d/constant/pcweProperties"
    ( cd "$d" && blockMesh > log.blockMesh 2>&1 && pcweFoam > log.pcweFoam 2>&1 )
    ( cd "$d" && python3 check.py 0.002/sourceTerm "$typ" )
}

OUT=$(run_src "$W/src_dipole" dipole) || true
say "    $OUT"
if echo "$OUT" | grep -q PASS; then
    pass "dipole source moments (m0=0, m1x!=0, odd mirror)"
else
    fail "dipole source moments"
fi

OUT=$(run_src "$W/src_quad" quadrupole) || true
say "    $OUT"
if echo "$OUT" | grep -q PASS; then
    pass "quadrupole source moments (m0=m1=0, odd mirror)"
else
    fail "quadrupole source moments"
fi

# --- T9 2D manufactured solution (non-symmetric grad U) ---------------------
say "T9  2D MMS (non-symmetric grad U)"
MMS2="$ROOT/tests/mms2D"

run_mms2()   # $1=dir $2=N -> L2
{
    local d="$1" n="$2"
    cp -r "$MMS2" "$d"
    rm -rf "$d"/0/psia "$d"/postProcessing "$d"/log.* 2>/dev/null || true
    sed -i "s/([0-9]\+ [0-9]\+ 1)/($n $n 1)/" "$d/system/blockMeshDict"
    local dt
    dt=$(python3 -c "print(0.2/$n)")
    sed -i "s/^deltaT .*/deltaT          $dt;/" "$d/system/controlDict"
    ( cd "$d" && blockMesh > log.blockMesh 2>&1 && python3 makeFields.py "$n" && pcweFoam > log.pcweFoam 2>&1 )
    tail -1 "$d/postProcessing/verification/error.dat" | awk '{print $2}'
}

E20=$(run_mms2 "$W/mms2d_20" 20)
E40=$(run_mms2 "$W/mms2d_40" 40)

say "    MMS2 L2: N=20 ${E20} -> N=40 ${E40}"
if [ -n "$E20" ] && [ -n "$E40" ] && awk -v a="$E20" -v b="$E40" 'BEGIN{exit !(b < 0.35*a)}'; then
    pass "2D operator second order under refinement"
else
    fail "2D operator: no convergence (${E20} -> ${E40})"
fi

# --- T10 conservative source mapping (coupledCavity) ------------------------
say "T10 conservative source mapping (coupledCavity)"
CAV="$ROOT/tutorials/coupledCavity"
d="$W/cav"
cp -r "$CAV" "$d"
rm -rf "$d"/processor* "$d"/postProcessing "$d"/log.* 2>/dev/null || true
sed -i 's/^endTime .*/endTime         3e-5;/' "$d/system/controlDict"
( cd "$d" && blockMesh > log.blockMesh 2>&1 && blockMesh -region acoustic > log.blockMeshAc 2>&1 && pimplePcweFoam > log.run 2>&1 )

if python3 - "$d/log.run" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
m = re.findall(r'flow = ([0-9.eE+-]+), acoustic = ([0-9.eE+-]+), scale = ([0-9.eE+-]+)', s)
ms = re.findall(r'scaled acoustic = ([0-9.eE+-]+)', s)
if not m or not ms:
    sys.exit(1)
f = float(m[-1][0])
sc = float(m[-1][2])
sa = float(ms[-1])
ok = abs(sc - 1.0) <= 1e-6 and abs(sa - f) <= 1e-10*abs(f)
sys.exit(0 if ok else 1)
PY
then
    pass "source integral preserved after mapping"
else
    fail "source integral not preserved"
fi

# --- T11 conservative source filter ----------------------------------------
say "T11 source low-pass filter"
if python3 "$ROOT/tests/sourceFilter/sourceFilterCheck.py" 2>&1 | tail -3 | grep -q PASS; then
    pass "source filter attenuates and preserves the integral"
else
    fail "source filter"
fi

# --- T12 restart continuity ------------------------------------------------
say "T12 restart continuity (history + PML state)"
if python3 "$ROOT/tests/restart/restartCheck.py" 2>&1 | tail -2 | grep -q PASS; then
    pass "restart reproduces the continuous run"
else
    fail "restart continuity"
fi

# --- T13 dipole directivity (2D) -------------------------------------------
say "T13 2D dipole directivity"
d="$W/dip2d"
cp -r "$ROOT/tests/dipole2D" "$d"
rm -rf "$d"/postProcessing "$d"/log.* "$d"/[0-9]*.* 2>/dev/null || true
if ( cd "$d" && ./Allrun > run.log 2>&1 && grep -q PASS run.log ); then
    pass "dipole directivity matches cos(theta)"
else
    fail "dipole directivity"
fi

# --- T14 harmonic cavity ---------------------------------------------------
say "T14 frequency-domain cavity (Dirichlet)"
d="$W/harmonic"
cp -r "$ROOT/tests/harmonicTube" "$d"
rm -rf "$d"/1 "$d"/log.* "$d"/constant/polyMesh 2>/dev/null || true
if ( cd "$d" && blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1 && python3 check.py 2>&1 | tail -1 | grep -q PASS ); then
    pass "harmonic solution matches the eigenfunction expansion"
else
    fail "harmonic cavity"
fi

# --- T15 variable density (generalised PCWE) --------------------------------
say "T15 generalised PCWE (density interface)"
if python3 "$ROOT/tests/variableRho/variableRhoReflection.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "density-interface reflection matches theory"
else
    fail "variable density"
fi

# --- T16 harmonic rigid cavity ----------------------------------------------
say "T16 frequency-domain cavity (rigid walls)"
d="$W/harmonicRigid"
cp -r "$ROOT/tests/harmonicRigid" "$d"
rm -rf "$d"/1 "$d"/log.* "$d"/constant/polyMesh 2>/dev/null || true
if ( cd "$d" && blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1 && python3 check.py 2>&1 | tail -1 | grep -q PASS ); then
    pass "rigid-wall harmonic solution matches the cosine expansion"
else
    fail "harmonic rigid cavity"
fi

# --- T17 source filter spectral response -----------------------------------
say "T17 source filter spectral response"
if ( cd "$W" && python3 "$ROOT/tests/sourceFilter/spectrum.py" 2>&1 | tail -1 | grep -q PASS ); then
    pass "filter gain decreases with wavenumber"
else
    fail "source filter spectrum"
fi

# --- T18 harmonic impedance tube -------------------------------------------
say "T18 frequency-domain tube with matched impedance"
d="$W/harmonicImp"
cp -r "$ROOT/tests/harmonicImpedance" "$d"
rm -rf "$d"/1 "$d"/log.* "$d"/constant/polyMesh 2>/dev/null || true
if ( cd "$d" && blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1 && python3 check.py 2>&1 | tail -1 | grep -q PASS ); then
    pass "matched impedance gives a uniform outgoing wave"
else
    fail "harmonic impedance"
fi

# --- T19 axisymmetric (2.5D) harmonic --------------------------------------
say "T19 axisymmetric manufactured solution"
d="$W/harmonicAx"
cp -r "$ROOT/tests/harmonicAxisym" "$d"
rm -rf "$d"/1 "$d"/log.* "$d"/constant/polyMesh 2>/dev/null || true
if ( cd "$d" && blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1 && python3 check.py 2>&1 | tail -1 | grep -q PASS ); then
    pass "axisymmetric operator matches the Bessel solution"
else
    fail "axisymmetric harmonic"
fi

# --- T20 acoustic sub-cycling ----------------------------------------------
say "T20 acoustic sub-cycling (coupledCavity)"
if python3 "$ROOT/tests/subcycling/checkSubcycling.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "flow untouched and acoustics converges with the sub-step count"
else
    fail "acoustic sub-cycling"
fi

# --- T21 input validation ---------------------------------------------------
say "T21 input validation (fail-fast)"
if python3 "$ROOT/tests/validation/checkValidation.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "non-positive c0 aborts and a valid case runs"
else
    fail "input validation"
fi

# --- T22 Lighthill tensor source (time domain) -----------------------------
say "T22 Lighthill tensor source (time-domain conversion)"
if python3 "$ROOT/tests/lighthillPulse/checkLighthillConversion.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "source equals c0^2/rho0 * integral(div(div(T))) dt"
else
    fail "Lighthill time-domain source"
fi

# --- T23 Lighthill tensor source (frequency domain) ------------------------
say "T23 Lighthill tensor source (frequency domain)"
if python3 "$ROOT/tests/lighthillHarmonic/checkLighthillHarmonic.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "harmonic Lighthill source matches the analytic pressure"
else
    fail "Lighthill harmonic source"
fi

# --- T24 Lighthill source advection ----------------------------------------
say "T24 Lighthill source advection (moving medium)"
if python3 "$ROOT/tests/lighthillAdvection/checkLighthillAdvection.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "steady source profile matches -(kx/U) sin(kx x)"
else
    fail "Lighthill source advection"
fi

# --- T25 in-situ Lighthill coupling ----------------------------------------
say "T25 in-situ Lighthill tensor coupling (coupledCavity)"
if python3 "$ROOT/tests/lighthillCoupling/checkLighthillCoupling.py" 2>&1 | tail -1 | grep -q PASS; then
    pass "tensor mapped conservatively and the coupled run completes"
else
    fail "Lighthill coupling"
fi

# ==========================================================================
say ""
if [ $FAIL -eq 0 ]; then
    say "RESULT: PASS (all libPCWE regression tests)"
    exit 0
else
    say "RESULT: FAIL ($FAIL test(s))"
    exit 1
fi
