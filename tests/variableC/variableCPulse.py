#!/usr/bin/env python3
"""Variable sound speed (smooth profile): pulse travel-time check.

1D [0,3], c(x) = 343 + 100 tanh((x-1.5)/0.15), Gaussian pulse at x=0.5,
PML both ends.  The probe at x=2.0 must peak at the travel time
    t = integral_{0.5}^{2.0} dx / c(x).
"""
import os
import shutil
import subprocess

import numpy as np

CASE = "/tmp/varc_pulse"
N = 3000
L = 3.0
DX = L/N
X0, X1 = 0.5, 2.0
C0, AMP, WID = 343.0, 100.0, 0.15


def cfun(x):
    return C0 + AMP*np.tanh((x - 1.5)/WID)


def theory_time():
    x = np.linspace(X0, X1, 200001)
    return np.trapz(1.0/cfun(x), x)


def write_case():
    for d in ["0", "constant", "system"]:
        os.makedirs(os.path.join(CASE, d), exist_ok=True)
    open(CASE + "/system/blockMeshDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices
(
    (0 0 0) (3 0 0) (3 0.01 0) (0 0.01 0)
    (0 0 0.001) (3 0 0.001) (3 0.01 0.001) (0 0.01 0.001)
);
blocks ( hex (0 1 2 3 4 5 6 7) (3000 1 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    left  { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((2 6 5 1)); }
    frontAndBack { type empty; faces ((0 1 5 4) (3 7 6 2)); }
);
""")
    open(CASE + "/system/fvSchemes", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    open(CASE + "/system/fvSolution", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "psia.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; } }
""")
    open(CASE + "/0/psia", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    left  { type zeroGradient; }
    right { type zeroGradient; }
    frontAndBack { type empty; }
}
""")
    vals = ["%.6f" % cfun((i + 0.5)*DX) for i in range(N)]
    with open(CASE + "/0/c", "w") as f:
        f.write("""FoamFile { version 2.0; format ascii; class volScalarField; object c; }
dimensions      [0 1 -1 0 0 0 0];
internalField   nonuniform List<scalar>
%d
(
""" % N)
        f.write("\n".join(vals))
        f.write("""
);
boundaryField
{
    left  { type zeroGradient; }
    right { type zeroGradient; }
    frontAndBack { type empty; }
}
""")
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              343;
rho0            1.206;
maxAcousticCo   0.4;
monitorInterval 10000;
initialisation
{
    type            gaussianPulse;
    origin          (0.5 0.005 0.0005);
    sigma           0.05;
    amplitude       1;
}
source { type none; }
pml
{
    active      yes;
    thickness   0.4;
    sigmaMax    8000;
    profile     quadratic;
}
""")
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.012;
deltaT          9.0e-7;
adjustTimeStep  false;
writeControl    timeStep;
writeInterval   100000;
writeFormat     ascii;
writePrecision  10;
runTimeModifiable false;
functions
{
    probes
    {
        type            probes;
        libs            ("libutilityFunctionObjects");
        writeControl    timeStep;
        writeInterval   1;
        fields          (psia);
        probeLocations
        (
            (2.0 0.005 0.0005)
        );
    }
}
""")


def run():
    shutil.rmtree(CASE + "/postProcessing", ignore_errors=True)
    for d in os.listdir(CASE):
        if d[0].isdigit() and d != "0":
            shutil.rmtree(os.path.join(CASE, d), ignore_errors=True)
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=CASE, check=True)


def check():
    d = np.loadtxt(CASE + "/postProcessing/probes/0/psia", comments="#")
    t, v = d[:, 0], d[:, 1]
    i = int(np.argmax(np.abs(v)))
    if 0 < i < len(t) - 1:
        y0, y1, y2 = v[i-1], v[i], v[i+1]
        den = (y0 - 2*y1 + y2)
        dt = 0.5*(y0 - y2)/den if abs(den) > 1e-30 else 0.0
        tp = t[i] + dt*(t[1] - t[0])
    else:
        tp = t[i]
    tth = theory_time()
    err = (tp - tth)/tth
    print("probe peak t=%.6e s  theory=%.6e s  err=%+.2f%%" % (tp, tth, 100*err))
    print("PASS" if abs(err) < 0.03 else "FAIL")


if __name__ == "__main__":
    write_case()
    run()
    check()
