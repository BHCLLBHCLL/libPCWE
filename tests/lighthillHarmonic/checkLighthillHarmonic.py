#!/usr/bin/env python3
"""Frequency-domain Lighthill source on a rigid 2D cavity.

T_xx = A cos(pi x) cos(pi y) (zero normal derivative at the walls), so
q = div(div(T)) = -pi^2 cos cos and the pressure Helmholtz solution is
p = C cos cos with C = -pi^2/(2 pi^2 - k^2).  With k = 1.5 pi, C = 4."""
import math
import os
import re
import shutil
import subprocess

import numpy as np

CASE = "/tmp/lighthill_harm"
N = 40
A = 1.0
C0, RHO = 1.0, 1.0
K = 1.5*math.pi
F = K*C0/(2*math.pi)
C_EXP = -math.pi**2/(2*math.pi**2 - K*K)


def write_case():
    for d in ["0", "constant", "system"]:
        os.makedirs(os.path.join(CASE, d), exist_ok=True)
    open(CASE + "/system/blockMeshDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 40 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    xMin { type patch; faces ((0 4 7 3)); }
    xMax { type patch; faces ((1 2 6 5)); }
    yMin { type patch; faces ((0 1 5 4)); }
    yMax { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
""")
    open(CASE + "/system/fvSchemes", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    open(CASE + "/system/fvSolution", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "psiaRe" { solver GAMG; smoother symGaussSeidel; tolerance 1e-12; relTol 0; } }
""")
    open(CASE + "/0/psiaRe", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object psiaRe; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    ".*" { type zeroGradient; }
}
""")
    vals = []
    for j in range(N):
        for i in range(N):
            x = (i + 0.5)/N
            y = (j + 0.5)/N
            vals.append("%.12e" % (A*math.cos(math.pi*x)*math.cos(math.pi*y)))
    with open(CASE + "/0/T", "w") as f:
        f.write("""FoamFile { version 2.0; format ascii; class volSymmTensorField; object T; }
dimensions      [1 -1 -2 0 0 0 0];
internalField   nonuniform List<symmTensor>
%d
(
""" % (N*N))
        f.write("\n".join("(%s 0 0 0 0 0)" % v for v in vals))
        f.write("""
)
;
boundaryField
{
    xMin { type zeroGradient; }
    xMax { type zeroGradient; }
    yMin { type zeroGradient; }
    yMax { type zeroGradient; }
    frontAndBack { type empty; }
}
""")
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              %g;
rho0            %g;
source
{
    type            lighthill;
}
harmonic
{
    frequency       %g;
    rigidWalls      true;
    iterations      2000;
    tolerance       1e-12;
}
""" % (C0, RHO, F))
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweHarmonicFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  12;
""")


if __name__ == "__main__":
    shutil.rmtree(CASE, ignore_errors=True)
    write_case()
    subprocess.run("blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1",
                   shell=True, cwd=CASE, check=True)

    txt = open(CASE + "/1/paMag").read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    vals = np.array([float(v) for v in m.group(2).split()])
    x = np.array([(i + 0.5)/N for j in range(N) for i in range(N)])
    y = np.array([(j + 0.5)/N for j in range(N) for i in range(N)])
    exact = abs(C_EXP)*np.abs(np.cos(math.pi*x)*np.cos(math.pi*y))
    sel = (x > 0.15) & (x < 0.85) & (y > 0.15) & (y < 0.85)
    err = np.linalg.norm(vals[sel] - exact[sel])/np.linalg.norm(exact[sel])
    print("k=%.4f  expected C=%.4f  paMag max=%.4e" % (K, C_EXP, vals.max()))
    print("interior relative L2 error = %.3e" % err)
    print("PASS" if err < 6e-2 else "FAIL")
