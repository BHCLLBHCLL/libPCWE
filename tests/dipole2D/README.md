# dipole2D — compact dipole directivity (2D)

A compact dipole (two opposite Gaussian monopoles separated by d = 0.02 m)
sits at the centre of a 2 m square with a PML on all sides.  Probes at
r = 0.3 m and theta = 0/45/60 degrees measure the `pa` amplitude at f.

Theory for a compact dipole: p(theta) ~ cos(theta).

## Observed (2026-12-08)

At **1 kHz**:

| theta | p/p0 | cos(theta) | error |
|---:|---:|---:|---:|
| 45 | 0.6853 | 0.7071 | -3.1 % |
| 60 | 0.4717 | 0.5000 | -5.7 % |

At 500 Hz the probes are only ~0.44 lambda from the source and the 0.25 m
PML (0.36 lambda) reflects strongly, giving -14 % / -21 %; the regression
therefore runs at 1 kHz.

## Run

    ./Allrun        # about one minute (check.py prints PASS/FAIL)

This is T13 in `tests/runPcweTests.sh`.
