#!/usr/bin/env python3
"""Axisymmetric (2.5D) manufactured solution:
psi = J0(kr r) cos(kz z), kr = 3.8317/R, kz = pi/H, driven by the
corresponding source; compare the numerical paMag with rho0 omega |psi|."""
import math
import re
import sys

import numpy as np

R, H = 0.1, 0.2
KR = 3.8317/R
KZ = math.pi/H
C0, RHO, F = 343.0, 1.206, 3390.6
OM = 2*math.pi*F

def j0(x):
    s = 0.0
    for m in range(25):
        s += (-1)**m*(x/2)**(2*m)/(math.factorial(m)**2)
    return s

txt = open("1/paMag").read()
m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
vals = np.array([float(v) for v in m.group(2).split()])
N = len(vals)
nr, nz = 50, 80
r = np.array([(i + 0.5)*R/nr for j in range(nz) for i in range(nr)])
z = np.array([(j + 0.5)*H/nz for j in range(nz) for i in range(nr)])
exact = RHO*OM*np.abs(np.array([j0(KR*ri) for ri in r])*np.cos(KZ*z))
err = np.linalg.norm(vals - exact)/np.linalg.norm(exact)
print("axisymmetric manufactured: relative L2 error = %.3e" % err)
print("PASS" if err < 0.02 else "FAIL")
sys.exit(0 if err < 0.02 else 1)
