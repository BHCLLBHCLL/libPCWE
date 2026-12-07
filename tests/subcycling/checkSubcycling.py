#!/usr/bin/env python3
"""Acoustic sub-cycling: the flow must be untouched and the sub-stepped
acoustic solution must converge as the number of sub-steps grows."""
import glob
import os
import re
import shutil
import subprocess
import tempfile

import numpy as np

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tutorials", "coupledCavity")


def field(path):
    t = open(path).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", t, re.S)
    if not m:
        return None
    return np.array([float(v) for v in m.group(2).split()])


def run(ns):
    d = tempfile.mkdtemp(prefix="cavsub_%d_" % ns)
    for f in os.listdir(BASE):
        src = os.path.join(BASE, f)
        if os.path.isdir(src):
            shutil.copytree(src, os.path.join(d, f))
        else:
            shutil.copy2(src, os.path.join(d, f))

    cd = os.path.join(d, "system/controlDict")
    s = open(cd).read()
    s = re.sub(r"^endTime .*", "endTime         5e-05;", s, flags=re.M)
    s = re.sub(r"^deltaT .*", "deltaT          1e-05;", s, flags=re.M)
    s = s.replace("writeInterval   20;", "writeInterval   1;")
    if ns > 1:
        s = s.replace("    mapInterval     1;", "    mapInterval     1;\n    subCycles       %d;" % ns)
    open(cd, "w").write(s)

    subprocess.run("blockMesh > log.blockMesh 2>&1 && blockMesh -region acoustic > log.blockMeshAc 2>&1",
                   shell=True, cwd=d, check=True)
    subprocess.run("pimplePcweFoam > log.run 2>&1", shell=True, cwd=d, check=True)

    p = field(os.path.join(d, "5e-05/p"))
    psi = field(os.path.join(d, "5e-05/acoustic/psia"))
    shutil.rmtree(d, ignore_errors=True)
    return p, psi


if __name__ == "__main__":
    res = {}
    for ns in (1, 2, 4, 8):
        res[ns] = run(ns)

    p0 = res[1][0]
    ok = True
    for ns in (2, 4, 8):
        dp = np.linalg.norm(res[ns][0] - p0)/max(np.linalg.norm(p0), 1e-300)
        print("subCycles=%d: flow p rel diff %.3e" % (ns, dp))
        ok = ok and dp < 1e-12

    d12 = np.linalg.norm(res[2][1] - res[1][1])
    d24 = np.linalg.norm(res[4][1] - res[2][1])
    d48 = np.linalg.norm(res[8][1] - res[4][1])
    print("psia differences: d(1,2)=%.3e d(2,4)=%.3e d(4,8)=%.3e" % (d12, d24, d48))
    ok = ok and d24 < d12 and d48 < d24 and d48 > 0

    print("PASS" if ok else "FAIL")
