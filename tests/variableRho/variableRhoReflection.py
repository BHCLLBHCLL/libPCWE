#!/usr/bin/env python3
"""Reflection at a density interface (generalised PCWE).

1D [0,3], rho = 1.2 (x<1.5) / 0.6 (x>1.5), c = 343 uniform, matched
impedance ends (Z = rho c on each side), source at x=0.5.  The steady field
in the left medium is fitted as Pi exp(-ikx) + Pr exp(+ikx);
theory r = (Z2 - Z1)/(Z2 + Z1) = -1/3.
"""
import os
import shutil
import subprocess

import numpy as np

CASE = "/tmp/var_rho"
C0 = 343.0
RHO1, RHO2 = 1.2, 0.6
F = 1000.0
DT = 1.2e-6
NP = 71
X0, X1 = 0.65, 1.80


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
    # impedance ends: Z = rho_local c
    open(CASE + "/0/psia", "w").write("""FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    left
    {
        type        pcweImpedance;
        rho0        %g;
        impedance   %g;
        value       uniform 0;
    }
    right
    {
        type        pcweImpedance;
        rho0        %g;
        impedance   %g;
        value       uniform 0;
    }
    frontAndBack { type empty; }
}
""" % (RHO1, RHO1*C0, RHO2, RHO2*C0))
    n = 3000
    dx = 3.0/n
    vals = ["%.6f" % (RHO1 if (i + 0.5)*dx < 2.0 else RHO2) for i in range(n)]
    with open(CASE + "/0/rho", "w") as f:
        f.write("""FoamFile { version 2.0; format ascii; class volScalarField; object rho; }
dimensions      [1 -3 0 0 0 0 0];
internalField   nonuniform List<scalar>
%d
(
""" % n)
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
    locs = "".join("            (%g 0.005 0.0005)\n" % x for x in np.linspace(X0, X1, NP))
    open(CASE + "/constant/pcweProperties", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              343;
rho0            1.2;
maxAcousticCo   0.4;
monitorInterval 10000;
initialisation { type none; }
source
{
    type            sinusoidalSphere;
    amplitude       10;
    frequency       FREQ;
    origin          (0.5 0.005 0.0005);
    sigma           0.004;
    duration        1e9;
    rampTime        0.005;
}
""".replace("FREQ", str(F)))
    open(CASE + "/system/controlDict", "w").write("""FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.03;
deltaT          DT;
adjustTimeStep  false;
writeControl    runTime;
writeInterval   0.03;
writeFormat     ascii;
writePrecision  10;
runTimeModifiable true;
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
LOCS        );
    }
}
""".replace("DT", str(DT)).replace("LOCS", locs))


def run():
    shutil.rmtree(CASE + "/postProcessing", ignore_errors=True)
    for d in os.listdir(CASE):
        if d[0].isdigit() and d != "0":
            shutil.rmtree(os.path.join(CASE, d), ignore_errors=True)
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=CASE, check=True)


def reflect():
    d = np.loadtxt(CASE + "/postProcessing/probes/0/psia", comments="#")
    t = d[:, 0]
    win = t >= t[-1] - 20.0/F
    tt = t[win]
    n = len(tt)
    hann = np.hanning(n)
    fr = np.fft.rfftfreq(n, tt[1] - tt[0])
    i = int(np.argmin(abs(fr - F)))
    amps = np.array([np.fft.rfft((d[win, k+1] - d[win, k+1].mean())*hann)[i]
                     for k in range(NP)])
    x = np.linspace(X0, X1, NP)
    k0 = 2*np.pi*F/C0
    m = (x >= X0 + 0.05) & (x <= X1)
    A = np.column_stack([np.exp(-1j*k0*x[m]), np.exp(1j*k0*x[m])])
    sol, res, rank, sv = np.linalg.lstsq(A, amps[m], rcond=None)
    Pi, Pr = sol
    return abs(Pr)/abs(Pi), np.linalg.norm(A @ sol - amps[m])/max(np.linalg.norm(amps[m]), 1e-300)


if __name__ == "__main__":
    write_case()
    run()
    R, err = reflect()
    Z1, Z2 = RHO1*C0, RHO2*C0
    Rth = abs((Z2 - Z1)/(Z2 + Z1))
    print("density interface: R=%.4e (theory %.4e) residual %.2e" % (R, Rth, err))
    print("PASS" if abs(R - Rth) < 0.02 else "FAIL")
