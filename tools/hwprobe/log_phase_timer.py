#!/usr/bin/env python3
"""Timestamp OpenFOAM log lines to attribute per-step phase costs.

Read-only: tails the log file (does not touch the solver).  Run while the job
is running, e.g.

    python3 log_phase_timer.py log.pimplePcweFoam 300

It prints a per-step table for AMI rebuild / correctPhi(pcorr) / U / p /
acoustics, plus averages.  The master rank writes the log, so the numbers are
the master's wall-clock view (all ranks are synchronised by collectives).
"""
import json
import re
import statistics
import sys
import time


def tail(path, duration, poll=0.02):
    rec = []
    end = time.time() + duration
    with open(path, "rb") as f:
        f.seek(0, 2)
        while time.time() < end:
            line = f.readline()
            if not line:
                time.sleep(poll)
                continue
            rec.append((time.time(), line.decode("utf-8", "replace").rstrip()))
    return rec


def parse(rec):
    steps, cur = [], None
    for t, s in rec:
        if s.startswith("Time = "):
            if cur:
                steps.append(cur)
            cur = {"step": s.split("=", 1)[1].strip()}
            continue
        if cur is None:
            continue
        if "AMI: Creating AMI" in s:
            cur.setdefault("ami_start", t)
        if "AMI: Patch target sum" in s:
            cur["ami_end"] = t
        if s.startswith("GAMG:  Solving for pcorr"):
            cur["pcorr"] = t
        if s.startswith("smoothSolver:  Solving for Ux"):
            cur["ux"] = t
        if s.startswith("smoothSolver:  Solving for Uz"):
            cur["uz"] = t
        if s.startswith("GAMG:  Solving for p,"):
            cur.setdefault("p1", t)
            cur["p2"] = t
        if s.startswith("diagonal:  Solving for psia"):
            cur["psia"] = t
        if s.startswith("ExecutionTime"):
            cur["exe"] = t
            m = re.search(r"ExecutionTime = ([0-9.]+)", s)
            cur["exe_s"] = float(m.group(1)) if m else None
    if cur:
        steps.append(cur)
    return steps


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "log.pimplePcweFoam"
    duration = float(sys.argv[2]) if len(sys.argv) > 2 else 120.0
    rec = tail(path, duration)
    print(f"captured {len(rec)} lines over {rec[-1][0] - rec[0][0]:.1f} s")
    steps = parse(rec)
    rows = [s for s in steps if "ami_start" in s and "exe" in s]
    if not rows:
        print("no complete step captured; run longer")
        return
    hdr = f"{'time':>12} {'AMI':>6} {'pcorr':>6} {'U':>5} {'p':>5} {'ac':>5} {'dStep':>6}"
    print(hdr)
    for i, s in enumerate(rows):
        ami = s["ami_end"] - s["ami_start"]
        pcorr = s["pcorr"] - s["ami_end"]
        u = s["uz"] - s["ux"]
        p = s["psia"] - s["p1"]
        ac = s["psia"] - s["p2"]
        d = s["exe_s"] - rows[i - 1]["exe_s"] if i else float("nan")
        print(f"{s['step']:>12} {ami:6.2f} {pcorr:6.2f} {u:5.2f} {p:5.2f} {ac:5.2f} {d:6.2f}")
    for name, key in [("AMI", "ami"), ("pcorr", "pcorr"), ("U", "u"), ("p", "p")]:
        vals = []
        for s in rows:
            if key == "ami":
                vals.append(s["ami_end"] - s["ami_start"])
            elif key == "pcorr":
                vals.append(s["pcorr"] - s["ami_end"])
            elif key == "u":
                vals.append(s["uz"] - s["ux"])
            else:
                vals.append(s["psia"] - s["p1"])
        print(f"mean {name:6s} {statistics.mean(vals):6.2f} s")


if __name__ == "__main__":
    main()
