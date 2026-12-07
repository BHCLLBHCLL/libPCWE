#!/usr/bin/env python3
"""Source low-pass (Laplacian smoothing): high-k attenuation + integral.

A 1D manufactured source with kx = 2000 (about 3 cells per wavelength) is
run for two steps with 0 and 20 filter passes; the written sourceTerm must
keep its volume integral but lose the high-k amplitude.
"""
import os
import re
import shutil
import subprocess

import numpy as np

CASE = "/tmp/srcfilter"
N = 3000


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


def write_props(passes):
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
    kx              2000;
    omega           100;
    u0              0;
    u1              0;
    writeSource     true;
    filterPasses    PASSES;
}
""".replace("PASSES", str(passes)))


def run(passes):
    write_props(passes)
    shutil.rmtree(os.path.join(CASE, "0.001"), ignore_errors=True)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=CASE, check=True)
    txt = open(os.path.join(CASE, "0.001/sourceTerm")).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    vals = np.array([float(v) for v in m.group(2).split()])
    return vals


if __name__ == "__main__":
    write_case()
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)
    s0 = run(0)
    s1 = run(20)
    dx = 3.0/N
    V = dx*dx*0.001
    i0 = s0.sum()*V
    i1 = s1.sum()*V
    m0 = np.abs(s0).max()
    m1 = np.abs(s1).max()
    print("passes=0  max=%.4e  integral=%.6e" % (m0, i0))
    print("passes=20 max=%.4e  integral=%.6e" % (m1, i1))
    di = abs(i1 - i0)/max(abs(i0), 1e-300)
    print("integral change %.2e, max ratio %.2e" % (di, m1/m0))
    ok = di < 1e-6 and m1 < 0.5*m0
    print("PASS" if ok else "FAIL")
