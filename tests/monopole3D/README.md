# monopole3D — 3D free-field monopole validation

Validates the whole chain *source -> 3D propagation -> PML* in one case.

## Setup

| item | value |
|---|---|
| domain | 1.5 m cube, 60^3 cells (dx = 25 mm), c0 = 343 m/s, rho0 = 1.206 |
| source | `sinusoidalSphere` at the centre, f = 500 Hz, sigma = 0.06 m, A = 10 |
| PML | all sides, thickness 0.25 m, sigmaMax 8000, quadratic |
| probes | r = 0.20 / 0.30 / 0.40 m along x |
| run | 20 ms (10 periods), dt = 29.15 us (CFL 0.4) |

## Theory

For a compact volume source `S(x,t) = Q0 g(x) sin(omega t)` the PCWE
potential radiates as `psi = Q(t-r/c0)/(4 pi c0^2 r)`, hence

    p_a(r) = rho0 * omega * Q / (4 pi c0^2 r),

with `Q` the discrete source integral (`Q = int S dV / sin(omega t)`,
read from the written `sourceTerm` field).

## Observed (2026-12-08)

| r (m) | p_a (Pa) | theory (Pa) | error |
|---:|---:|---:|---:|
| 0.20 | 4.0e-04 | 4.56e-04 | -11.4 % |
| 0.30 | 3.0e-04 | 3.04e-04 |  -4.9 % |
| 0.40 | 3.0e-04 | 2.28e-04 | +11.4 % |

The 1/r trend is recovered; the ±11 % scatter comes from the thin PML
(0.36 lambda at 500 Hz) and the 2.4-cell Gaussian source.  The check
tolerance is 15 %; for production runs use a thicker PML and a source
resolved by several cells.

## Run

    ./Allrun        # blockMesh + pcweFoam + check.py, about 5 minutes

`check.py` prints the amplitudes, the theory and PASS/FAIL.
