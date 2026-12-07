# libPCWE regression tests

`runPcweTests.sh` runs the checks below (a few minutes in total):

| ID | Check | Pass criterion |
|----|-------|----------------|
| T1 | sponge layer, geometry `normal` | E/E0 < 0.6 after 0.1 s |
| T2 | sponge layer, geometry `radial` | E/E0 < 0.6 |
| T3 | sponge disabled | E/E0 > 0.9 |
| T4 | source requested beyond the last snapshot | `outOfRange error` aborts and prints the available window; `hold` completes |
| T5 | sponge decay rate | E/E0 at t = 0.5 s within 20% of exp(-sigma t) |
| T6 | convective correction, uniform mean flow | pulse centroids at c0 ± u (0.790 / 1.390 m) |
| T7 | full convective operator, 1D MMS | L2 decreases under refinement; `withDivergence` matches `standard` |
| T8 | dipole / quadrupole sources | dipole: m0 = 0, m1x != 0, odd under x-mirror; quadrupole: m0 = m1 = 0, odd under x-mirror |
| T9 | 2D MMS with non-symmetric grad(U) | L2 drops by ~4x from N=20 to N=40 |
| T10 | conservative source mapping (coupledCavity) | acoustic source integral equals the flow-side integral after scaling |

T1-T6 work on temporary copies of `tutorials/pulse1D`; T7 uses
`tests/mms1D`, T8 `tests/sources2D`, T9 `tests/mms2D` and T10
`tutorials/coupledCavity` (each has its own README). The repository is never
modified.

```sh
source $WM_PROJECT_DIR/etc/bashrc
./Allwmake
./tests/runPcweTests.sh
```

The script exits non-zero if any check fails, so it can be used directly as a
CI gate.
