#!/usr/bin/env python3
"""Phase E: in-situ Lighthill coupling.

The flow-side T = rho0 u(x)u is mapped to the acoustic mesh with the
locally conservative projection and handed to the acoustic solver
(source::type lighthill).  Checks: the mapping preserves the Txx integral
and the run completes."""
import os
import re
import shutil
import subprocess
import tempfile

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tutorials", "coupledCavity")


def field(path):
    t = open(path).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s+(\d+)\s*\((.*?)\)\s*;", t, re.S)
    if not m:
        return None
    return m.group(2).split()


def run():
    d = tempfile.mkdtemp(prefix="lh_coupling_")
    for f in os.listdir(BASE):
        src = os.path.join(BASE, f)
        if os.path.isdir(src):
            shutil.copytree(src, os.path.join(d, f))
        else:
            shutil.copy2(src, os.path.join(d, f))

    cd = os.path.join(d, "system/controlDict")
    s = open(cd).read()
    s = re.sub(r"^endTime .*", "endTime         3e-05;", s, flags=re.M)
    s = s.replace("    mapInterval     1;", "    mapInterval     1;\n    lighthill      true;")
    open(cd, "w").write(s)

    ap = os.path.join(d, "constant/acoustic/pcweProperties")
    a = open(ap).read()
    a = a.replace("source { type none; }", "source { type lighthill; writeSource true; }")
    open(ap, "w").write(a)

    subprocess.run("blockMesh > log.blockMesh 2>&1 && blockMesh -region acoustic > log.blockMeshAc 2>&1",
                   shell=True, cwd=d, check=True)
    r = subprocess.run("pimplePcweFoam > log.run 2>&1", shell=True, cwd=d)

    log = open(os.path.join(d, "log.run")).read()
    ok_run = (r.returncode == 0) and ("End" in log)
    m = re.findall(r"Txx integrals flow = ([0-9.eE+-]+), acoustic = ([0-9.eE+-]+)", log)
    ok_map = False
    ratio = None
    if m:
        f, a = float(m[-1][0]), float(m[-1][1])
        ratio = a/f if f != 0 else float("inf")
        ok_map = abs(ratio - 1.0) < 1e-6
    ok_tensor = "Lighthill tensor mapped" in log

    shutil.rmtree(d, ignore_errors=True)
    return ok_run, ok_tensor, ok_map, ratio


if __name__ == "__main__":
    ok_run, ok_tensor, ok_map, ratio = run()
    print("run completed: %s" % ok_run)
    print("tensor mapped: %s" % ok_tensor)
    print("Txx integral ratio acoustic/flow = %s" % ratio)
    ok = ok_run and ok_tensor and ok_map
    print("PASS" if ok else "FAIL")
