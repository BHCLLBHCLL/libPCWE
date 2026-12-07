#!/usr/bin/env python3
"""Check dipole/quadrupole source moments on the uniform 60x60 mesh.

dipole:      m0 = 0, m1 along x nonzero, source odd under x -> 1-x
quadrupole:  m0 = m1 = 0, source even under x -> 1-x
"""
import re
import sys

path = sys.argv[1] if len(sys.argv) > 1 else "0.002/sourceTerm"
typ = sys.argv[2] if len(sys.argv) > 2 else "dipole"

s = open(path).read()
m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", s, re.S)
if m is None:
    raise SystemExit("cannot parse " + path + " (uniform source?)")
n = int(m.group(1))
vals = [float(v) for v in m.group(2).split()]
assert len(vals) == n, (len(vals), n)

N = 60
dx = 1.0 / N
V = dx * dx * 0.01
x = [(i % N + 0.5) * dx for i in range(n)]
y = [(i // N + 0.5) * dx for i in range(n)]

m0 = sum(v * V for v in vals)
m1x = sum(v * V * (x[i] - 0.5) for i, v in enumerate(vals))
m1y = sum(v * V * (y[i] - 0.5) for i, v in enumerate(vals))
scale = sum(abs(v) * V for v in vals)
vmax = max(abs(v) for v in vals)

def idx(i, j):
    return i + j * N

# Both the dipole and the lateral quadrupole are odd under x -> 1-x
asym = max(abs(vals[idx(i, j)] + vals[idx(N - 1 - i, j)])
           for i in range(N) for j in range(N))

print("%s n=%d m0=%.3e m1x=%.3e m1y=%.3e sum|S|V=%.3e vmax=%.3e mirror=%.3e"
      % (typ, n, m0, m1x, m1y, scale, vmax, asym))

ok = (
    abs(m0) < 1e-10 * scale
    and abs(m1y) < 1e-10 * scale
    and asym < 1e-6 * vmax
)
if typ == "dipole":
    ok = ok and abs(m1x) > 1e-3 * scale
else:
    ok = ok and abs(m1x) < 1e-10 * scale

print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
