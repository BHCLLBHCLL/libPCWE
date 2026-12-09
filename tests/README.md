# libPCWE regression tests

`runPcweTests.sh` runs the checks below (about five minutes in total):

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
| T11 | source low-pass filter | near-Nyquist peak attenuated, volume integral preserved |
| T12 | restart continuity | restarted run reproduces the continuous run |
| T13 | 2D dipole directivity | p45/p0 and p60/p0 within 15% of cos(theta) |
| T14 | harmonic cavity (Dirichlet) | paMag within 3% of the eigenfunction expansion |
| T15 | generalised PCWE (density interface) | reflection within 2% of (Z2-Z1)/(Z2+Z1) |
| T16 | harmonic cavity (rigid walls) | paMag within 3% of the cosine expansion |
| T17 | source filter spectral response | gain decreases with k (0.955 at k dx=0.1 to 0.157 at k dx=2) |
| T22 | Lighthill tensor source (time domain) | source equals c0^2/rho0*integral(div(div(T))) dt to 3.7e-5 |
| T23 | Lighthill tensor source (frequency domain) | paMag within 6% of the analytic pressure |
| T24 | Lighthill source advection (moving medium) | steady profile within 2% of -(kx/U) sin(kx x) |
| T25 | in-situ Lighthill tensor coupling | tensor mapped conservatively (integral ratio 1.0); run completes |
| T18 | harmonic tube with matched impedance | |pa| uniform within 2% of rho0*Q/(2 c0) |
| T19 | axisymmetric (2.5D) manufactured solution | relative L2 within 2e-2 (measured 3.5e-4) |
| T20 | acoustic sub-cycling | flow bit-identical; acoustics converges with the sub-step count |
| T21 | input validation (fail-fast) | non-positive c0 aborts; valid case runs |

T1-T6 work on temporary copies of `tutorials/pulse1D`; T7 uses
`tests/mms1D`, T8 `tests/sources2D`, T9 `tests/mms2D`, T10
`tutorials/coupledCavity`, T11 `tests/sourceFilter`, T12 `tests/restart`
and T13 `tests/dipole2D` (each has its own README). The repository is never
modified.

```sh
source $WM_PROJECT_DIR/etc/bashrc
./Allwmake
./tests/runPcweTests.sh
```

The script exits non-zero if any check fails, so it can be used directly as a
CI gate.
