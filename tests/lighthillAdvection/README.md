# lighthillAdvection — Lighthill source advection (Phase C)

For the moving medium the source potential satisfies the auxiliary
transport equation

    dS/dt + U.grad(S) = q/rho0,        q = div(div(T))

solved with the solver mean flow `Ubar`.  The case supplies `0/Ubar` and
`0/S` (inlet `fixedValue 0`, outlet `zeroGradient`).

## Verification (2026-12-09)

1D [0,1.5], U = 1.5, `T_xx = cos(kx x)` with kx = pi/1.5; the steady
solution is `S = -(kx/U) sin(kx x)` (inlet S = 0).  After 1.2 s (more than
one domain traverse):

    source max = 1.3932   (exact 1.3962)
    interior relative L2 error = 8.3e-03

This is T24 in `tests/runPcweTests.sh`.