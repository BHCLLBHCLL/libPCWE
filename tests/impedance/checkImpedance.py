#!/usr/bin/env python3
"""Check the pcweImpedance reflection against theory.

    python3 checkImpedance.py <f> <Z/Z0> <abs tolerance>
"""
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import impedanceReflection as ir

f = float(sys.argv[1]) if len(sys.argv) > 1 else 500.0
Zf = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01

ir.write_case()
Z = Zf*ir.Z0
ir.write_props(f, Z)
ir.run()
R, err = ir.reflect(f)
Rth = abs((Z - ir.Z0)/(Z + ir.Z0))

print("pcweImpedance f=%.0f Hz  Z=%.1f Z0  R=%.4e (theory %.4e)  residual %.2e"
      % (f, Zf, R, Rth, err))
ok = abs(R - Rth) < tol
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
