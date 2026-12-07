# mms1D — manufactured solution for the full PCWE convective operator

Verifies the convective terms of `pcweSolver` against an analytic solution:

    psi(x,t) = A sin(kx x) cos(omega t),   U(x) = (u0 + u1 x, 0, 0)

with psi = 0 at both walls (consistent `fixedValue` BCs). The manufactured
source is

    S = psi_tt - c0^2 psi_xx + conv
    conv = 2 U psi_xt + U u1 psi_x + U (u1 psi_x + U psi_xx)
           [+ u1 (psi_t + U psi_x)   for flowFormulation withDivergence]

The `+conv` sign follows the assembler: `fvMatrix::operator+=` subtracts the
field from the source, so the solved equation is
`psi_tt - c0^2 laplacian(psi) = S - conv`, i.e. the physical PCWE
`D2psi/Dt2 - c0^2 laplacian(psi) = S`.

## Run

    ./Allrun 300            # N=300, dt = 0.3*dx
    ./runConvergence.sh     # N=150/300/600, standard + withDivergence

`constant/pcweProperties::verification` writes
`postProcessing/verification/error.dat` (time, L2, Linf).

## Observed behaviour (2026-12-08, after the start-up/BDF2 fixes)

With `convectionScheme plain`, t = 0.2:

| study | settings | L2 |
|---|---|---|
| temporal | N=300, dt = 1e-3 / 5e-4 / 2.5e-4 | 1.088e-5 / 1.089e-5 / 1.092e-5 |
| spatial | dt=1e-5, N=150/300/600 (t=0.05) | 1.075e-5 / 1.861e-6 / 2.783e-7 |

The temporal error is below the spatial floor (dt-independent), i.e. the
scheme is second order in time; the spatial study shows an observed order
>= 2.5. T7 in `tests/runPcweTests.sh` uses the 150 → 300 refinement
(4.63e-5 → 1.09e-5).

Two start-up errors had to be removed to reach this:

1. the first step sets `psi^{-1} = psi^0 + 0.5 dt^2 psi_tt^0`; `psi_tt^0`
   must include the source and the convective term with the correct sign
   (minus `conv`), otherwise a `0.5 dt` velocity error makes the run
   first-order in time;
2. `2 U.grad(psi_t)` now uses a BDF2 estimate of `psi_t` once three levels
   are available (`psiOld2`); BDF1 was first order.

## Notes

- `convectionScheme skew` (the production default) is energy conserving for
  div(U)=0, but adds 0.5*div(U)*grad(psi) when the supplied Ubar is not
  divergence-free. The manufactured source assumes the plain form; test the
  skew path with a divergence-free Ubar.
- `makeFields.py N [u0] [u1]` must be called with the same u0/u1 as
  `pcweProperties`, otherwise the Ubar field and the source disagree.
