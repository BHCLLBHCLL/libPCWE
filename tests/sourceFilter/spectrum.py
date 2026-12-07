#!/usr/bin/env python3
"""Spectral response of the source low-pass filter.

For several wavenumbers kx the source is run with 0 and N filter passes and
the peak ratio is recorded; the gain should follow the discrete Laplacian
smoothing factor (1 + alpha*lambda_k)^N.
"""
import os
import re
import shutil
import subprocess

import numpy as np

CASE = "/tmp/srcfilter_spec"
N = 3000
PASSES = 20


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
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.001;
deltaT          0.0005;
adjustTimeStep  false;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  12;
runTimeModifiable false;
""")


def write_props(kx, passes):
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              1;
rho0            1;
maxAcousticCo   0.4;
monitorInterval 1000000;
initialisation { type none; }
source
{
    type            manufactured1D;
    amplitude       1;
    kx              KX;
    omega           1;
    u0              0;
    u1              0;
    writeSource     true;
    filterPasses    PASSES;
}
""".replace("KX", str(kx)).replace("PASSES", str(passes)))


def run(kx, passes):
    write_props(kx, passes)
    shutil.rmtree(os.path.join(CASE, "0.001"), ignore_errors=True)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=CASE, check=True)
    txt = open(os.path.join(CASE, "0.001/sourceTerm")).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    vals = np.array([float(v) for v in m.group(2).split()])
    return np.abs(vals).max()


if __name__ == "__main__":
    shutil.rmtree(CASE, ignore_errors=True)
    write_case()
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)

    print("%8s %12s %12s %10s" % ("kx", "S0", "S20", "gain"))
    gains = {}
    for kx in (100.0, 300.0, 600.0, 1000.0, 2000.0):
        s0 = run(kx, 0)
        s1 = run(kx, PASSES)
        gains[kx] = s1/s0
        print("%8.0f %12.4e %12.4e %10.4f" % (kx, s0, s1, s1/s0))

    ok = gains[100.0] > 0.9 and gains[2000.0] < 0.3
    print("PASS" if ok else "FAIL")
