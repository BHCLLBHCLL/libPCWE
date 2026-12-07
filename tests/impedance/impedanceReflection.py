#!/usr/bin/env python3
"""Reflection coefficient of the pcweImpedance boundary (1D tube).

Domain [-1.5, 1.5], PML on the low side (absorbs the left-going wave),
pcweImpedance on the right wall, compact source at x = -0.3.  The steady
field between the source and the wall is fitted as Pi exp(-ikx) + Pr exp(+ikx);
theory: R = |(Z - rho0 c0)/(Z + rho0 c0)|.
"""
import os
import shutil
import subprocess

import numpy as np

CASE = "/tmp/imp_rf2"
C0 = 343.0
RHO = 1.206
Z0 = RHO * C0
DT = 1.2e-6
NP = 61
X0, X1 = 0.05, 0.95

VS = """FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices
(
    (-1.5 0 0) ( 1.5 0 0) ( 1.5 0.01 0) (-1.5 0.01 0)
    (-1.5 0 0.001) ( 1.5 0 0.001) ( 1.5 0.01 0.001) (-1.5 0.01 0.001)
);
blocks ( hex (0 1 2 3 4 5 6 7) (3000 1 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    left  { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((2 6 5 1)); }
    frontAndBack { type empty; faces ((0 1 5 4) (3 7 6 2)); }
);
"""

SCHEMES = """FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""

SOLUTION = """FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers { "psia.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; } }
"""


def xs():
    return np.linspace(X0, X1, NP)


def write_case():
    for d in ["0", "constant", "system"]:
        os.makedirs(os.path.join(CASE, d), exist_ok=True)
    open(CASE + "/system/blockMeshDict", "w").write(VS)
    open(CASE + "/system/fvSchemes", "w").write(SCHEMES)
    open(CASE + "/system/fvSolution", "w").write(SOLUTION)


def write_psia(Z):
    s = """FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    left  { type zeroGradient; }
    right
    {
        type        pcweImpedance;
        rho0        %g;
        impedance   %g;
        value       uniform 0;
    }
    frontAndBack { type empty; }
}
""" % (RHO, Z)
    open(CASE + "/0/psia", "w").write(s)


def write_props(f, Z):
    write_psia(Z)
    locs = "".join("            (%g 0.005 0.0005)\n" % x for x in xs())
    s = """FoamFile { version 2.0; format ascii; class dictionary; object pcweProperties; }
c0              343;
rho0            1.206;
maxAcousticCo   0.4;
monitorInterval 1000;
initialisation { type none; }
source
{
    type            sinusoidalSphere;
    amplitude       10;
    frequency       FREQ;
    origin          (-0.3 0.005 0.0005);
    sigma           0.004;
    duration        1e9;
    rampTime        0.005;
}
pml
{
    active      yes;
    thickness   0.9;
    sigmaMax    10000;
    profile     quadratic;
    side        low;
}
""".replace("FREQ", str(f))
    open(CASE + "/constant/pcweProperties", "w").write(s)
    c = """FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     pcweFoam;
libs            (libPCWE);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         TEND;
deltaT          DT;
adjustTimeStep  false;
writeControl    runTime;
writeInterval   TEND;
writeFormat     ascii;
writePrecision  10;
timeFormat      general;
timePrecision   8;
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
""".replace("TEND", str(max(0.06, 30.0/f))).replace("DT", str(DT)).replace("LOCS", locs)
    open(CASE + "/system/controlDict", "w").write(c)


def run():
    shutil.rmtree(CASE + "/postProcessing", ignore_errors=True)
    for d in os.listdir(CASE):
        if d[0].isdigit() and d != "0":
            shutil.rmtree(os.path.join(CASE, d), ignore_errors=True)
    subprocess.run("blockMesh > log.blockMesh 2>&1", shell=True, cwd=CASE, check=True)
    subprocess.run("pcweFoam > log.pcweFoam 2>&1", shell=True, cwd=CASE, check=True)


def reflect(f):
    d = np.loadtxt(CASE + "/postProcessing/probes/0/psia", comments="#")
    t = d[:, 0]
    win = t >= t[-1] - 20.0/f
    tt = t[win]
    n = len(tt)
    hann = np.hanning(n)
    fr = np.fft.rfftfreq(n, tt[1] - tt[0])
    i = int(np.argmin(abs(fr - f)))
    amps = np.array([np.fft.rfft((d[win, k+1] - d[win, k+1].mean())*hann)[i]
                     for k in range(NP)])
    x = xs()
    k0 = 2*np.pi*f/C0
    lo = X0 + 0.05
    hi = min(lo + 1.5*(2*np.pi/k0), X1)
    m = (x >= lo) & (x <= hi)
    A = np.column_stack([np.exp(-1j*k0*x[m]), np.exp(1j*k0*x[m])])
    sol, res, rank, sv = np.linalg.lstsq(A, amps[m], rcond=None)
    Pi, Pr = sol
    return abs(Pr)/abs(Pi), np.linalg.norm(A @ sol - amps[m])/max(np.linalg.norm(amps[m]), 1e-300)


if __name__ == "__main__":
    write_case()
    for Zf in [1.0, 2.0]:
        for f in [500.0, 2000.0]:
            Z = Zf*Z0
            write_props(f, Z)
            run()
            R, err = reflect(f)
            Rth = abs((Z - Z0)/(Z + Z0))
            print("f=%7.0f  Z=%.1f Z0  R=%.3e (theory %.3e)  res=%.2e"
                  % (f, Zf, R, Rth, err), flush=True)
