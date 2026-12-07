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

## Observed behaviour (2026-12-08)

With `convectionScheme plain`:

| study | settings | L2 at t=0.2 |
|---|---|---|
| spatial | dt=1e-5, N=150/300/600 | 1.07e-5 / 1.95e-6 / 9.8e-7 |
| temporal | N=300, dt=1e-3 / 5e-4 / 2.5e-4 | 4.18e-4 / 2.06e-4 / 1.00e-4 |

The spatial operator is second-order; the temporal behaviour is **first
order**, because `2 U.grad(psi_t)` uses the explicit BDF1 estimate
`(psi^n - psi^{n-1})/dt`. A BDF2 estimate needs psi^{n-2} and is the next
accuracy item (see `docs/performance-2026-12-07.md` follow-up).

## Notes

- `convectionScheme skew` (the production default) is energy conserving for
  div(U)=0, but adds 0.5*div(U)*grad(psi) when the supplied Ubar is not
  divergence-free. The manufactured source assumes the plain form; test the
  skew path with a divergence-free Ubar.
- `makeFields.py N [u0] [u1]` must be called with the same u0/u1 as
  `pcweProperties`, otherwise the Ubar field and the source disagree.
