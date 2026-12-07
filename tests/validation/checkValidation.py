#!/usr/bin/env python3
"""Input validation: a non-positive c0 must abort with a clear message and a
valid case must still run."""
import os
import re
import shutil
import subprocess
import sys

CASE = "/tmp/pcwe_validation"


def write_case():
    for d in ["0", "constant", "system"]:
        os.makedirs(os.path.join(CASE, d), exist_ok=True)
    open(CASE + "/system/blockMeshDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices
(
    (0 0 0) (1 0 0) (1 0.01 0) (0 0.01 0)
    (0 0 0.001) (1 0 0.001) (1 0.01 0.001) (0 0.01 0.001)
);
blocks ( hex (0 1 2 3 4 5 6 7) (100 1 1) simpleGrading (1 1 1) );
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
solvers { "psia.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; } }
""")
    open(CASE + "/0/psia", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    ".*" { type zeroGradient; }
}
""")
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.0001;
deltaT          0.0001;
adjustTimeStep  false;
writeControl    timeStep;
writeInterval   100;
writeFormat     ascii;
runTimeModifiable false;
""")


def props(c0, co):
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              %g;
rho0            1;
maxAcousticCo   %g;
monitorInterval 1000000;
initialisation { type none; }
source { type none; }
""" % (c0, co))


if __name__ == "__main__":
    shutil.rmtree(CASE, ignore_errors=True)
    write_case()
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)

    props(-1.0, 0.4)
    subprocess.run("pcweFoam > log.bad 2>&1", shell=True, cwd=CASE)
    bad = open(CASE + "/log.bad").read()
    ok_bad = "c0 must be positive" in bad

    props(1.0, 0.4)
    r = subprocess.run("pcweFoam > log.good 2>&1", shell=True, cwd=CASE)
    ok_good = (r.returncode == 0)

    print("non-positive c0 aborts: %s" % ok_bad)
    print("valid case runs: %s" % ok_good)
    print("PASS" if (ok_bad and ok_good) else "FAIL")
    sys.exit(0 if (ok_bad and ok_good) else 1)
