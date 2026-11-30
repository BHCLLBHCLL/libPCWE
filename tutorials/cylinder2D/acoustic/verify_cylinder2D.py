#!/usr/bin/env python3
"""
cylinder2D verification (PCWE_DEV.md section 7.2, CYLinCF-01 parameters)

Checks the PCWE far field (probes r = 0.3 ... 1.25 m) against:

  - V6: dominant acoustic frequency vs. the CFD lift frequency (< 1 %)
        and vs. the Strouhal estimate f = St*U/d, St = 0.2 (< 3 %)
  - V5: radial decay p_rms ~ r^-0.5 (2D cylindrical spreading, +- 0.05)
  - V5: ABSOLUTE amplitude vs. the 2D Curle dipole semi-analytic value
        p_rms(r, 90deg) = F_y,rms * sqrt(k/(8 pi r)),
        F_y = 0.5*rho0*U^2*d*C_L  (lift per unit length)  (< 3 dB)
  - directivity: dipole 8-shape; Lp(90deg) - Lp(0deg) > 10 dB at r = 1 m
  - V9: mapping conservation (parsed from log.pcweMapSources)

Usage: python3 verify_cylinder2D.py [--case DIR] [--cfd CASE]
"""
import argparse
import os
import re
import sys

import numpy as np

# Benchmark parameters (CYLinCF-01)
RHO0 = 1.2
C0 = 343.5
U = 10.0
D = 0.02
ST_REF = 0.2

RADII = [0.3, 0.5, 0.75, 1.0, 1.25]
NANG = 12

# Analysis window (drop the initial ramp-up periods)
T_LO = 0.32
T_HI = 0.50

PASS_F_CFD = 0.01      # V6: vs CFD lift frequency
PASS_F_ST = 0.03       # V6: vs Strouhal estimate
PASS_R_EXP = 0.05      # V5: |alpha + 0.5| <= 0.05
PASS_DB = 3.0          # V5: vs Curle semi-analytic amplitude
PASS_DIP = 10.0        # directivity: Lp(90) - Lp(0) > 10 dB


def dominant_frequency(t, x, fmin=10.0, fmax=1000.0):
    """Parabolically interpolated spectral peak of the Hann-windowed DFT."""
    dt = t[1] - t[0]
    n = len(x)
    x = x - np.mean(x)
    win = np.hanning(n)
    spec = np.abs(np.fft.rfft(x*win))
    freqs = np.fft.rfftfreq(n, dt)
    sel = (freqs >= fmin) & (freqs <= fmax)
    idx = np.where(sel)[0]
    k = idx[np.argmax(spec[sel])]
    # parabolic interpolation in log-magnitude
    if 0 < k < len(spec) - 1:
        y0, y1, y2 = np.log(spec[k-1] + 1e-30), np.log(spec[k] + 1e-30), \
            np.log(spec[k+1] + 1e-30)
        denom = (y0 - 2*y1 + y2)
        if abs(denom) > 1e-30:
            k = k + 0.5*(y0 - y2)/denom
    return freqs.min() + k*(freqs[1] - freqs[0]) if len(freqs) < 2 else \
        k*(freqs[1] - freqs[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=".")
    ap.add_argument("--cfd", default="../cfd")
    args = ap.parse_args()
    case = args.case
    cfd = args.cfd

    ok = True

    # ------------------------------------------------------------------
    # Acoustic probe data: postProcessing/probes/<startTime>/pa
    # ------------------------------------------------------------------
    probes_dir = None
    pd = os.path.join(case, "postProcessing/probes")
    if os.path.isdir(pd):
        times = sorted(os.listdir(pd), key=lambda s: float(s) if
                       re.fullmatch(r"\d+(\.\d+)?", s) else -1)
        for tname in reversed(times):
            if os.path.isfile(os.path.join(pd, tname, "pa")):
                probes_dir = os.path.join(pd, tname)
                break

    if probes_dir is None:
        print("MISSING postProcessing/probes/*/pa - run the case first")
        return 1

    data = np.loadtxt(os.path.join(probes_dir, "pa"), comments="#")
    t = data[:, 0]
    p = data[:, 1:]           # (n, 60): r fastest, then angle

    win = (t >= T_LO) & (t <= T_HI)
    tw = t[win]
    pw = p[win, :]

    print("=" * 68)
    print(f"cylinder2D PCWE verification "
          f"(window {T_LO}-{T_HI} s, {win.sum()} samples)")
    print("=" * 68)

    # ------------------------------------------------------------------
    # V6: frequencies
    # ------------------------------------------------------------------
    # probe (r=1.0, theta=90 deg) has index 3 + 4*12 = 51
    i90_r1 = RADII.index(1.0)*NANG + 3
    f_ac = dominant_frequency(tw, pw[:, i90_r1])

    # CFD lift frequency
    fc_file = os.path.join(cfd, "postProcessing/forceCoeffs/0",
                           "coefficient.dat")
    f_cfd = None
    cl_rms = None
    if os.path.isfile(fc_file):
        rows = np.loadtxt(fc_file, comments="#")
        tc = rows[:, 0]
        # find the Cl column by header
        with open(fc_file) as f:
            hdr = [l for l in f if l.startswith("#")]
        cl_col = None
        for line in hdr:
            m = re.search(r"Cl\s*$", line)
            if m:
                # columns: Time Cm Cd Cl ... -> last entry named exactly Cl
                names = line.replace("#", "").split()
                for k, nm in enumerate(names):
                    if nm == "Cl":
                        cl_col = k
        if cl_col is None:
            cl_col = 3
        cw = (tc >= T_LO) & (tc <= T_HI)
        cl = rows[cw, cl_col]
        f_cfd = dominant_frequency(tc[cw], cl)
        cl_rms = float(np.sqrt(np.mean(cl**2)))

    f_st = ST_REF*U/D

    print(f"  acoustic peak frequency      : {f_ac:10.2f} Hz")
    if f_cfd:
        print(f"  CFD lift frequency           : {f_cfd:10.2f} Hz"
              f"   (V6 pass < {100*PASS_F_CFD:g} %:"
              f" {abs(f_ac-f_cfd)/f_cfd*100:.2f} %)")
        if abs(f_ac - f_cfd)/f_cfd >= PASS_F_CFD:
            ok = False
            print("  FAIL: acoustic vs lift frequency mismatch")
    print(f"  Strouhal estimate (St=0.2)   : {f_st:10.2f} Hz"
          f"   (pass within {100*PASS_F_ST:g} %:"
          f" {abs(f_ac-f_st)/f_st*100:.2f} %)")
    if abs(f_ac - f_st)/f_st >= PASS_F_ST:
        ok = False
        print("  FAIL: frequency vs Strouhal estimate")
    print(f"  measured St = f*d/U          : {f_ac*D/U:10.4f}")

    # ------------------------------------------------------------------
    # V5: radial decay along the lift axis (theta = 90 deg)
    # ------------------------------------------------------------------
    i90 = 3   # angle index of 90 deg
    rms90 = []
    for ri, r in enumerate(RADII):
        i = ri*NANG + i90
        rms90.append(np.sqrt(np.mean(pw[:, i]**2)))
    rms90 = np.array(rms90)

    alpha = np.polyfit(np.log(RADII), np.log(rms90), 1)[0]
    print()
    print("  p_rms at theta=90 deg       :",
          "  ".join(f"r={r}:{v:.5f}" for r, v in zip(RADII, rms90)))
    print(f"  radial decay exponent        : {alpha:10.4f}"
          f"   (2D cylindrical: -0.5, pass +- {PASS_R_EXP:g})")
    if abs(alpha + 0.5) > PASS_R_EXP:
        ok = False
        print("  FAIL: radial decay exponent out of tolerance")

    # ------------------------------------------------------------------
    # V5: absolute amplitude vs 2D Curle dipole semi-analytic
    # ------------------------------------------------------------------
    if cl_rms is not None:
        k = 2*np.pi*f_ac/C0
        # lift per unit length: F = 0.5*rho0*U^2*d*CL
        F_rms = 0.5*RHO0*U*U*D*cl_rms
        r_ref = 1.0
        p_ref = F_rms*np.sqrt(k/(8*np.pi*r_ref))

        p_meas = rms90[RADII.index(r_ref)]
        db = 20*np.log10(p_meas/p_ref)
        print()
        print(f"  C_L,rms (CFD)                : {cl_rms:10.4f}"
              f"   -> F_rms = {F_rms:.4f} N/m")
        print(f"  Curle 2D dipole p_rms(r=1)  : {p_ref:10.5f} Pa")
        print(f"  PCWE p_rms(r=1, 90 deg)      : {p_meas:10.5f} Pa"
              f"   -> {db:+.2f} dB"
              f"   (pass +- {PASS_DB:g} dB)")
        if abs(db) >= PASS_DB:
            ok = False
            print("  FAIL: amplitude vs semi-analytic out of tolerance")

    # ------------------------------------------------------------------
    # Directivity at r = 1.0 m
    # ------------------------------------------------------------------
    ri = RADII.index(1.0)
    dirn = []
    for a in range(NANG):
        i = ri*NANG + a
        dirn.append(np.sqrt(np.mean(pw[:, i]**2)))
    dirn = np.array(dirn)
    lp = 20*np.log10(np.array(dirn)/2e-5)

    dip = lp[3] - max(lp[0], lp[6])
    # dipole fit: |sin(theta)| with theta from +x axis
    theta = np.arange(NANG)*30.0
    shape = np.abs(np.sin(np.radians(theta)))
    err = np.sqrt(np.mean((dirn/np.max(dirn) - shape)**2))
    print()
    print("  directivity Lp [dB] at r=1.0 :",
          " ".join(f"{v:.1f}" for v in lp))
    print(f"  Lp(90) - Lp(max null)        : {dip:10.2f} dB"
          f"   (dipole 8-shape, pass > {PASS_DIP:g} dB)")
    print(f"  dipole |sin(theta)| fit RMS  : {err:10.4f}"
          "   (shape residual, < 0.25)")
    if dip <= PASS_DIP:
        ok = False
        print("  FAIL: directivity not dipole-like")
    if err >= 0.25:
        ok = False
        print("  FAIL: directivity shape deviates from dipole")

    # ------------------------------------------------------------------
    # V9: mapping conservation from log
    # ------------------------------------------------------------------
    logmap = os.path.join(case, "log.pcweMapSources")
    if os.path.isfile(logmap):
        txt = open(logmap).read()
        m = re.search(r"Max mapping conservation error \(V9\): ([0-9.eE+-]+)",
                      txt)
        if m:
            v9 = float(m.group(1))
            print()
            print(f"  V9 mapping conservation err   : {v9:10.3e}"
                  f"   (pass < 0.01)")
            if v9 >= 0.01:
                ok = False
                print("  FAIL: mapping conservation")

    print("=" * 68)
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
