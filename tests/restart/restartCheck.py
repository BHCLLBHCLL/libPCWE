#!/usr/bin/env python3
"""Restart continuity: a run restarted from a written time must reproduce
the continuous run (time history and PML state are restored)."""
import os
import re
import shutil
import subprocess

import numpy as np

BASE = "/tmp/pcwe_restart"
A = BASE + "/A"
B = BASE + "/B"
N = 3000
DT = 1.0e-6
TWRITE = 0.002


def write_case(case):
    for d in ["0", "constant", "system"]:
        os.makedirs(os.path.join(case, d), exist_ok=True)
    open(case + "/system/blockMeshDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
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
    open(case + "/system/fvSchemes", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    open(case + "/system/fvSolution", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "psia.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; } }
""")
    open(case + "/0/psia", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    left  { type zeroGradient; }
    right { type zeroGradient; }
    frontAndBack { type empty; }
}
""")
    open(case + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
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
    open(case + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.004;
deltaT          %g;
adjustTimeStep  false;
writeControl    timeStep;
writeInterval   2000;
writeFormat     ascii;
writePrecision  12;
runTimeModifiable false;
""" % DT)


def read_field(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if m is None:
        m = re.search(r"internalField\s+uniform\s+([0-9.eE+-]+);", txt)
        return np.full(N, float(m.group(1)))
    return np.array([float(v) for v in m.group(2).split()])


if __name__ == "__main__":
    shutil.rmtree(BASE, ignore_errors=True)
    write_case(A)
    subprocess.run("blockMesh > log.blockMesh 2>&1 && pcweFoam > log.pcweFoam 2>&1",
                   shell=True, cwd=A, check=True)
    shutil.copytree(A, B)
    for d in os.listdir(B):
        if d[0].isdigit() and float(d) > TWRITE + 1e-12:
            shutil.rmtree(os.path.join(B, d))
    s = open(B + "/system/controlDict").read()
    s = s.replace("startTime       0;", "startTime       %g;" % TWRITE)
    open(B + "/system/controlDict", "w").write(s)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=B, check=True)

    a = read_field(A + "/0.004/psia")
    b = read_field(B + "/0.004/psia")
    err = np.linalg.norm(a - b)/max(np.linalg.norm(a), 1e-300)
    print("continuous vs restarted: relative L2 difference = %.3e" % err)
    print("PASS" if err < 1e-6 else "FAIL")
