#!/usr/bin/env python3
"""Compact dipole directivity: p(theta) ~ cos(theta)."""
import math
import sys

import numpy as np

F = 1000.0
THETA = [0.0, 45.0, 60.0]

d = np.loadtxt("postProcessing/probes/0/pa", comments="#")
t = d[:, 0]
win = t >= t[-1] - 6.0/F
tt = t[win]
n = len(tt)
w = np.hanning(n)
fr = np.fft.rfftfreq(n, tt[1] - tt[0])
i = int(np.argmin(abs(fr - F)))
amps = [2*abs(np.fft.rfft((d[win, k+1] - d[win, k+1].mean())*w)[i])/w.sum()
        for k in range(3)]

print("amplitudes:", ["%.4e" % a for a in amps])
ok = True
for k in (1, 2):
    ratio = amps[k]/amps[0]
    th = math.cos(math.radians(THETA[k]))
    err = (ratio - th)/th
    print("theta=%2.0f deg: p/p0=%.4f  theory cos=%.4f  err=%+.1f%%"
          % (THETA[k], ratio, th, 100*err))
    ok = ok and abs(err) < 0.15
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
