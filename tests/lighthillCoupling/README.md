# lighthillCoupling — in-situ Lighthill tensor coupling (Phase E)

`pcweInSitu { lighthill true; }` makes the coupler build the Lighthill
tensor of the incompressible flow on the flow mesh

    T = rho0 u (x) u

map it to the acoustic mesh with the same **locally conservative**
projection as the scalar source (raw overlap volume / target cell
volume), and hand it to the acoustic solver (`source::type lighthill`),
which solves the auxiliary transport equation and the wave equation.

## Verification (2026-12-10)

coupledCavity, three flow steps:

    run completed: True
    tensor mapped: True
    Txx integral ratio acoustic/flow = 1.0

i.e. the tensor mapping preserves the component integral cell by cell.

## Notes

- T currently contains only the Reynolds-stress part; the
  (p - c0^2 rho) delta and viscous terms are not added (they are usually
  negligible for low Mach incompressible flows);
- a quantitative far-field comparison against FWH/analytic references is
  still to be done.

This is T25 in `tests/runPcweTests.sh`.