#!/usr/bin/env python3
"""1D harmonic tube with matched impedance at both ends: |pa| must be
uniform and equal to rho0*c0*Q/2 (two outgoing waves)."""
import math
import re
import sys

import numpy as np

C0, RHO, AMP, SIG = 343.0, 1.206, 10.0, 0.02
Q = AMP*math.sqrt(2*math.pi)*SIG
PTH = RHO*Q/(2.0*C0)

txt = open("1/paMag").read()
m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
vals = np.array([float(v) for v in m.group(2).split()])
N = len(vals)
x = (np.arange(N) + 0.5)/N
sel = (x > 0.1) & (x < 0.9)

mean = vals[sel].mean()
spread = (vals[sel].max() - vals[sel].min())/mean
err = (mean - PTH)/PTH

print("theory |pa| = rho0*Q/(2 c0) = %.6e Pa" % PTH)
print("mid region: mean %.6e Pa, spread %.3e, error %+.2f%%" % (mean, spread, 100*err))
ok = abs(err) < 0.02 and spread < 0.02
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
