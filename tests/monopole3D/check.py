#!/usr/bin/env python3
"""3D free-field monopole: compare the pa amplitude at three radii with
rho0*omega*Q/(4*pi*r), Q taken from the discrete source integral."""
import glob
import math
import re

import numpy as np

C0, RHO = 343.0, 1.206
F = 500.0
OMEGA = 2*math.pi*F
PROBES = [0.20, 0.30, 0.40]

d = np.loadtxt("postProcessing/probes/0/pa", comments="#")
t = d[:, 0]
win = t >= t[-1] - 5.0/F
tt = t[win]
n = len(tt)
hann = np.hanning(n)
fr = np.fft.rfftfreq(n, tt[1] - tt[0])
i = int(np.argmin(abs(fr - F)))
amps = []
for k in range(len(PROBES)):
    sig = d[win, k+1] - d[win, k+1].mean()
    amps.append(2*abs(np.fft.rfft(sig*hann)[i])/hann.sum())

# discrete source strength Q from the written source field at a time where
# sin(omega t) is not small
dirs = sorted(glob.glob("[0-9]*"), key=lambda s: float(s))[1:]
src = None
for td in reversed(dirs):
    txt = open(td + "/sourceTerm").read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if m:
        vals = np.array([float(v) for v in m.group(2).split()])
        ts = float(td)
        Q = vals.sum()*(0.025**3)/math.sin(OMEGA*ts)
        src = (ts, Q)
        break

print("source time %.6g  Q = %.6e" % src)
ok = True
for r, a in zip(PROBES, amps):
    pth = RHO*OMEGA*src[1]/(4*math.pi*C0*C0*r)
    err = (a - pth)/pth
    print("r=%.2f m  pa=%.4f Pa  theory=%.4f Pa  err=%+.1f%%" % (r, a, pth, 100*err))
    ok = ok and abs(err) < 0.15
print("PASS" if ok else "FAIL")
