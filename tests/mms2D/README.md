# mms2D — manufactured solution for the 2D full PCWE operator

Verifies the 2D/3D convective operator, in particular the tensor contraction
in `(U.grad U).grad psi` with a **non-symmetric** mean-flow gradient:

    psi(x,y,t) = A sin(kx x) sin(ky y) cos(omega t)
    U(x,y)     = (a y, b x, 0),   div(U) = 0

The solver builds `Ubar` analytically for this source type, so the
verification does not depend on a hand-written boundary field.

## Manufactured source

    S = psi_tt - c0^2 (psi_xx + psi_yy) + conv
    conv = 2 U.grad(psi_t) + (U.grad U).grad(psi) + U.grad(U.grad(psi))
    U.grad(U) = (a b x, a b y, 0)

(the `+` sign is because `fvMatrix::operator+=` subtracts the field from the
source, so the solved equation is `psi_tt - c0^2 lap(psi) = S - conv`).

## Run

    ./Allrun 60
    ./runConvergence.sh     # N=30/60/120, dt=0.2*dx

## Observed (2026-12-08)

| N | L2 (t=0.1 s) | order |
|---:|---:|---:|
| 30  | 4.4696e-05 | - |
| 60  | 1.1151e-05 | 2.00 |
| 120 | 2.7844e-06 | 2.00 |

Second order in space and time, i.e. the non-symmetric contraction is
implemented correctly and the start-up/BDF2 fixes carry over to 2D.
The fast regression test T9 uses N=20 -> 40.
