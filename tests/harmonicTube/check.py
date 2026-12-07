#!/usr/bin/env python3
"""1D driven cavity with Dirichlet walls (off resonance): compare paMag with
the eigenfunction expansion of the Helmholtz equation."""
import math
import os
import re
import subprocess
import sys

import numpy as np

C0, RHO, F, AMP, SIG, L = 343.0, 1.206, 100.0, 10.0, 0.02, 1.0
OMEGA = 2*math.pi*F
K = OMEGA/C0
X0 = 0.5

import os
if not os.path.exists("1/paMag"):
    subprocess.run("blockMesh > log.blockMesh 2>&1 && pcweHarmonicFoam > log.run 2>&1", shell=True, check=True)
txt = open("1/paMag").read()
m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
vals = np.array([float(v) for v in m.group(2).split()])
N = len(vals)
x = (np.arange(N) + 0.5)*(L/N)

xq = np.linspace(0, L, 20001)
Sq = AMP*np.exp(-(xq - X0)**2/(2*SIG**2))

def psi_analytic(xx):
    tot = 0.0
    for n in range(1, 200):
        kn = n*math.pi/L
        Sn = 2*np.trapz(Sq*np.sin(n*math.pi*xq/L), xq)/L
        tot += -Sn/(C0**2*(K**2 - kn**2))*math.sin(n*math.pi*xx/L)
    return tot

ok = True
for xp in (0.20, 0.35, 0.80):
    i = int(np.argmin(abs(x - xp)))
    pth = OMEGA*RHO*abs(psi_analytic(x[i]))
    err = (vals[i] - pth)/pth
    print("x=%.2f  paMag=%.6e  theory=%.6e  err=%+.2f%%" % (x[i], vals[i], pth, 100*err))
    ok = ok and abs(err) < 0.03
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
