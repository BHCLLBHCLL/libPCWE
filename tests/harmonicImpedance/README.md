# harmonicImpedance — finite impedance (Robin) walls, frequency domain

`harmonic { impedance Z; }` switches `pcweHarmonicFoam` to the finite
impedance boundary

    dPsi/dn = -(i omega rho0 / Z) Psi

implemented as the FV Robin coefficient `Psi_b = Psi_P/(1 + i omega rho0/(Z delta))`.
The complex Helmholtz system is assembled densely and solved with LAPACK
`zgesv` (small cases: at most 20000 cells).

## Verification (2026-12-08)

1D tube [0,1], 500 cells, matched ends `Z = rho0 c0 = 413.658`, Gaussian
source at x = 0.5, f = 245 Hz (kL = 4.5, away from the rigid resonances).
Two outgoing waves must give a **uniform** amplitude

    |pa| = rho0 Q / (2 c0) = 8.813e-04 Pa.

Measured over x in [0.1, 0.9]: mean **8.779e-04 Pa** (error -0.39%),
spatial spread 0.26% - a clean non-reflecting solution.

## Modes

| dict | walls | solver |
|---|---|---|
| (none) | Dirichlet | real GAMG |
| rigidWalls true | rigid (Neumann) | matrix-free complex BiCGStab |
| impedance Z | Robin | dense complex LU (LAPACK zgesv) |

## Limitations

- the dense solve is limited to small cases (20000 cells); larger meshes
  need a sparse complex solver;
- uniform c0/rho0 only;
- the source is a single Gaussian.

## Run

    ./Allrun        # about 1 s (T18)
