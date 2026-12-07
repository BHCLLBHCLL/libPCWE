# variableC — variable sound speed (smooth media)

The solver reads an optional field `0/c`.  When present it replaces the
uniform `c0` in the wave operator, i.e. it solves

    psi_tt = c(x)^2 laplacian(psi)

and uses `max(c)` for the acoustic Courant number.  This covers **smooth**
temperature/density stratifications (constant rho) such as a thermal plume
or a heated casing.

## Verification: pulse travel time

1D domain [0,3], 3000 cells, smooth profile

    c(x) = 343 + 100 tanh((x - 1.5)/0.15)   [m/s]

Gaussian pulse at x = 0.5, PML on both ends, probe at x = 2.0.  With no
source the pulse travels along the characteristics; the probe must peak at

    t = integral_{0.5}^{2.0} dx / c(x).

Observed (2026-12-08): peak at 5.15742e-03 s, theory 5.16012e-03 s,
error **-0.05 %** (PASS, tolerance 3 %).

## Run

    ./runVariableCTest.sh      # about one minute

## Limitation

The discretisation multiplies the cell-centred `c^2` by the Laplacian
(non-conservative form), which is consistent for smooth profiles but smears
a **sharp** interface.  An earlier sharp-step test (343 -> 686 at x = 1.5)
gave R = 0.18 against the theoretical 0.33 with a large fit residual, i.e. a
stair-case interface is not resolved; a conservative/interface-correct
discretisation is future work.  Variable **density** (the full generalised
PCWE) is also still open.
