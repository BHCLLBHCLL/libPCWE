# restart — restart continuity (time history + PML state)

A 1D pulse case with a split-field PML on both ends is run from t = 0 to
t = 0.004 s and compared with a run that is restarted at t = 0.002 s from
the written fields.

## What is restored

- the previous time level `<field>_0` (leapfrog velocity),
- the split-field PML components `psiaX/Y/Z` and their old levels
  `psiaXOld/YOld/ZOld` (written with AUTO_WRITE, read with READ_IF_PRESENT),
- `psia` is reconstructed as `psiaX + psiaY + psiaZ` on a PML restart.

Without these, the solver restarts with zero velocity and a reset layer,
producing a visible start-up transient.

## Result (2026-12-08)

    continuous vs restarted: relative L2 difference = 7.5e-11

i.e. the restart is exact to round-off.  The check is T12 in
`tests/runPcweTests.sh` (about 30 s).

## Run

    python3 restartCheck.py
