#!/usr/bin/env python3
"""Time-domain Lighthill source: the solver source must equal
c0^2/rho0 * integral(q) dt with q = div(div(T)).

T_xx = A sin(kx x) (time independent), so q = -A kx^2 sin(kx x) and
S = c0^2/rho0 * q * t.  The solver sourceTerm is compared with it."""
import math
import os
import re
import shutil
import subprocess

import numpy as np

CASE = "/tmp/lighthill_td"
N = 300
A = 1.0
KX = math.pi/3.0
C0, RHO = 1.0, 1.0
DT = 1e-4
TEND = 2e-4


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
blocks ( hex (0 1 2 3 4 5 6 7) (300 1 1) simpleGrading (1 1 1) );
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
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    open(CASE + "/system/fvSolution", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "psia.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; } "S" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; } }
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
    open(CASE + "/0/S", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object S; }
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    left  { type zeroGradient; }
    right { type zeroGradient; }
    frontAndBack { type empty; }
}
""")
    dx = 3.0/N
    vals = []
    for i in range(N):
        x = (i + 0.5)*dx
        vals.append("%.12e" % (A*math.cos(KX*x)))
    with open(CASE + "/0/T", "w") as f:
        f.write("""FoamFile { version 2.0; format ascii; class volSymmTensorField; object T; }
dimensions      [1 -1 -2 0 0 0 0];
internalField   nonuniform List<symmTensor>
%d
(
""" % N)
        f.write("\n".join("(%s 0 0 0 0 0)" % v for v in vals))
        f.write("""
)
;
boundaryField
{
    ".*" { type zeroGradient; }
}
""")
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              %g;
rho0            %g;
maxAcousticCo   0.4;
monitorInterval 1000000;
initialisation { type none; }
source
{
    type            lighthill;
    writeSource     true;
}
""" % (C0, RHO))
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         2e-04;
deltaT          1e-04;
adjustTimeStep  false;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  12;
runTimeModifiable false;
""")


if __name__ == "__main__":
    shutil.rmtree(CASE, ignore_errors=True)
    write_case()
    subprocess.run("blockMesh > log.blockMesh 2>&1 && pcweFoam > log.pcweFoam 2>&1",
                   shell=True, cwd=CASE, check=True)

    txt = open(CASE + "/0.0002/sourceTerm").read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    s = np.array([float(v) for v in m.group(2).split()])

    dx = 3.0/N
    x = np.array([(i + 0.5)*dx for i in range(N)])
    q = -A*KX*KX*np.cos(KX*x)
    exact = (C0**2/RHO)*q*TEND

    # exclude the boundary cells (the FV div(div) boundary treatment)
    sel = slice(3, N - 3)
    err = np.linalg.norm(s[sel] - exact[sel])/np.linalg.norm(exact[sel])
    print("source max %.4e  exact max %.4e" % (np.abs(s).max(), np.abs(exact).max()))
    print("interior relative L2 error = %.3e" % err)
    print("PASS" if err < 1e-3 else "FAIL")
