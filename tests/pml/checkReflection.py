#!/usr/bin/env python3
"""Run one PML reflection case and exit non-zero if R exceeds Rmax.

    python3 checkReflection.py <f> <thickness> <sigmaMax> <Rmax>
"""
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import pmlReflection as pr

f = float(sys.argv[1]) if len(sys.argv) > 1 else 2000.0
L = float(sys.argv[2]) if len(sys.argv) > 2 else 0.15
smax = float(sys.argv[3]) if len(sys.argv) > 3 else 20000.0
Rmax = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05

pr.write_case()
pr.write_props(f, L, smax)
pr.run()
R, err, cond = pr.reflect(f)

print("PML f=%.0f Hz  L=%.3f m  sigmaMax=%.0f  R=%.3e  (residual %.2e, cond %.1f)"
      % (f, L, smax, R, err, cond))
print("PASS" if R < Rmax else "FAIL")
sys.exit(0 if R < Rmax else 1)
