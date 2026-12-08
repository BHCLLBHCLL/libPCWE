# lighthillHarmonic — Lighthill tensor source (frequency domain)

`source { type lighthill; }` in `pcweHarmonicFoam` reads `T`
(volSymmTensorField), computes `q = div(div(T))` [Pa/m^2] and adds the
imaginary potential source derived in
[../../docs/lighthill-source-derivation-2026-12-08.md](../../docs/lighthill-source-derivation-2026-12-08.md):

    S_psi = -i q/(omega rho0)      (psi ~ e^{i omega t})
    b     = -S_psi = +i q/(omega rho0)

The source requires a complex boundary path (`rigidWalls` or `impedance`).

## Verification (2026-12-09)

Rigid 2D cavity [0,1]^2, 40x40, `T_xx = cos(pi x) cos(pi y)`,
`k = 1.5 pi` (f = 0.75 Hz with c0 = 1).  The analytic pressure is
`p = C cos cos` with `C = -pi^2/(2 pi^2 - k^2) = 4`.

    paMag max = 3.78   (expected 4)
    interior relative L2 error = 5.7 %   (2.7 % at 80x80)

The remaining error is dominated by the boundary cells of `div(div(T))`
(a first-order FV boundary effect; it halves under mesh refinement), hence
the 6 % regression tolerance.

This is T23 in `tests/runPcweTests.sh`.