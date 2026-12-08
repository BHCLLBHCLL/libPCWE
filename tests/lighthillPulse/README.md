# lighthillPulse — Lighthill tensor source (time domain)

`source { type lighthill; }` reads the tensor `T` (volSymmTensorField) and
uses the pressure-equation source

    q = div(div(T))          [Pa/m^2]

integrated in time, as derived in
[../../docs/lighthill-source-derivation-2026-12-08.md](../../docs/lighthill-source-derivation-2026-12-08.md):

    source = c0^2/rho0 * integral(q) dt      [m^2/s^3]

(the solver's RHS is `c0^2 S_psi` with `S_psi = (1/rho0) integral(q) dt`).

## Verification (2026-12-09)

1D domain, `T_xx = A cos(kx x)` with `kx = pi/3` (zero normal derivative at
the walls, consistent with the zero-gradient BC), `c0 = rho0 = 1`,
two steps of `dt = 1e-4`:

    interior relative L2 error = 3.7e-05

(the first/last three cells are excluded: `div(div(T))` has a boundary-cell
discretisation effect).

## Notes

- `T` is read once from the starting time directory; time-dependent tensor
  snapshots are not interpolated yet.
- the boundary cells of `div(div(T))` depend on the tensor BC; use a `T`
  whose normal derivative matches the BC (e.g. cosine profiles).

This is T22 in `tests/runPcweTests.sh`.
