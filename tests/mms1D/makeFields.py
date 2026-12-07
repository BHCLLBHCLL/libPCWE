#!/usr/bin/env python3
"""Write the exact initial psi and the linear mean flow Ubar for the MMS case.

Assumes the uniform blockMesh [0,3] x [0,0.01] x [0,0.001] with N cells in x.
psi(x,0) = A sin(kx x)  (psi_t(0) = 0 for the cos(omega t) time dependence)
U(x)     = (u0 + u1*x, 0, 0)
"""
import math
import os
import sys

N = int(sys.argv[1]) if len(sys.argv) > 1 else 300
A = 1.0
KX = math.pi
L = 3.0
# Must match pcweProperties::source (u0/u1) and the solver's Ubar field.
U0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.3
U1 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2

dx = L / N
os.makedirs("0", exist_ok=True)

with open("0/psia", "w") as f:
    f.write("""FoamFile
{
    version 2.0; format ascii; class volScalarField; object psia;
}
dimensions      [0 2 -1 0 0 0 0];
internalField   nonuniform List<scalar>
%d
(
""" % N)
    for i in range(N):
        x = (i + 0.5) * dx
        f.write("  %.15g\n" % (A * math.sin(KX * x)))
    f.write(""");
boundaryField
{
    left  { type fixedValue; value uniform 0; }
    right { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
""")

with open("0/Ubar", "w") as f:
    f.write("""FoamFile
{
    version 2.0; format ascii; class volVectorField; object Ubar;
}
dimensions      [0 1 -1 0 0 0 0];
internalField   nonuniform List<vector>
%d
(
""" % N)
    for i in range(N):
        x = (i + 0.5) * dx
        f.write("  (%.15g 0 0)\n" % (U0 + U1 * x))
    f.write(""");
boundaryField
{
    left  { type fixedValue; value uniform (%.15g 0 0); }
    right { type fixedValue; value uniform (%.15g 0 0); }
    frontAndBack { type empty; }
}
""" % (U0, U0 + U1 * L))
