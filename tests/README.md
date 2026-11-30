# libPCWE regression tests

`runPcweTests.sh` runs four fast checks (about one minute in total):

| ID | Check | Pass criterion |
|----|-------|----------------|
| T1 | sponge layer, geometry `normal` | E/E0 < 0.6 after 0.1 s |
| T2 | sponge layer, geometry `radial` | E/E0 < 0.6 |
| T3 | sponge disabled | E/E0 > 0.9 |
| T4 | source requested beyond the last snapshot | `outOfRange error` aborts and prints the available window; `hold` completes |
| T5 | sponge decay rate | E/E0 at t = 0.5 s within 20% of exp(-sigma t) |

Each test works on a temporary copy of `tutorials/pulse1D`, so the repository is
never modified. The OpenFOAM environment and a built libPCWE are required:

```sh
source $WM_PROJECT_DIR/etc/bashrc
./Allwmake
./tests/runPcweTests.sh
```

The script exits non-zero if any check fails, so it can be used directly as a
CI gate.
