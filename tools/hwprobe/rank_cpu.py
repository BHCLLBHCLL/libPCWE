#!/usr/bin/env python3
"""Sample per-rank CPU time over a window and detect master/worker imbalance.

    python3 rank_cpu.py [seconds] [case-substring]

Groups pimplePcweFoam ranks by ppid (mpirun) and prints CPU seconds consumed
per rank (utime+stime delta).  A healthy distributed step has all ranks within
a few percent; a master doing serial FWH/IO work shows up as an outlier.
"""
import collections
import os
import sys
import time


def snapshot(sub):
    d = collections.defaultdict(list)
    for p in os.listdir("/proc"):
        if not p.isdigit():
            continue
        try:
            cwd = os.readlink("/proc/%s/cwd" % p)
            if sub not in cwd:
                continue
            st = open("/proc/%s/stat" % p).read().split()
            if st[1] != "(pimplePcweFoam)":
                continue
            d[int(st[3])].append((int(p), cwd, (int(st[13]) + int(st[14])) / 100.0))
        except OSError:
            pass
    return d


def main():
    secs = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
    sub = sys.argv[2] if len(sys.argv) > 2 else "openfoam_laptop_thermal"
    a = snapshot(sub)
    t0 = time.time()
    time.sleep(secs)
    b = snapshot(sub)
    dt = time.time() - t0
    print("window %.1f s" % dt)
    for pp, lst in sorted(a.items()):
        m = {p: c for p, _, c in b.get(pp, [])}
        rows = sorted(((p, m.get(p, 0) - c, cwd) for p, cwd, c in lst), key=lambda r: -r[1])
        if not rows:
            continue
        cs = [r[1] for r in rows]
        print("== %s  n=%d" % (rows[0][2].split("/")[-1][:60], len(rows)))
        print("   cpu/wall median %.2f  min %.2f  max %.2f" % (sorted(cs)[len(cs) // 2], min(cs), max(cs)))
        print("   top3:", [(p, round(c, 1)) for p, c, _ in rows[:3]])


if __name__ == "__main__":
    main()
