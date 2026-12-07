#!/usr/bin/env python3
"""Exact initial field psi = A sin(kx x) sin(ky y) on an N x N uniform mesh."""
import math
import os
import sys

N = int(sys.argv[1]) if len(sys.argv) > 1 else 30
A, KX, KY, L = 1.0, math.pi, math.pi, 1.0
dx = L / N
os.makedirs("0", exist_ok=True)

lines = []
for j in range(N):
    y = (j + 0.5) * dx
    for i in range(N):
        x = (i + 0.5) * dx
        lines.append("%.15g" % (A * math.sin(KX * x) * math.sin(KY * y)))

with open("0/psia", "w") as f:
    f.write("""FoamFile { version 2.0; format ascii; class volScalarField; object psia; }
dimensions      [0 2 -1 0 0 0 0];
internalField   nonuniform List<scalar>
%d
(
""" % (N * N))
    f.write("\n".join(lines))
    f.write("""
);
boundaryField
{
    xMin { type fixedValue; value uniform 0; }
    xMax { type fixedValue; value uniform 0; }
    yMin { type fixedValue; value uniform 0; }
    yMax { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
""")
