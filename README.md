# libPCWE

Perturbed Convective Wave Equation (PCWE) hybrid aeroacoustics for OpenFOAM-v2412.

Solves the second-order convective wave equation for the acoustic scalar
potential `psia` driven by incompressible flow pressure sources:

```
(1/c0^2) D2(psia)/Dt2 - laplacian(psia) = -(1/(rho0*c0^2)) Dp_ic/Dt

p_a = rho0*D(psia)/Dt,   u_a = -grad(psia),   rho_a = p_a/c0^2
```

Documentation: the full development strategy, theory and progress log
live in [PCWE_DEV.md](PCWE_DEV.md) (Chinese).

## Layout

```
src/libPCWE/          library: pcweAdvective BC, pcweSponge fvOption
applications/solvers/pcweFoam   the PCWE solver
tutorials/pulse1D/    1D Gaussian pulse vs d'Alembert (V2/V4) + echo test
tutorials/pulse2D/    2D cylindrical wave: speed, energy, sponge checks
```

## Build

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
./Allwmake
```

By default the products are installed into the repository tree
(`platforms/lib/libPCWE.so`, `platforms/bin/pcweFoam`) which is
sandbox/CI friendly. Set `LIBPCWE_LOCAL_INSTALL=0` to install into
`$WM_PROJECT_USER_DIR` instead.

## Run the tutorials

```sh
cd tutorials/pulse1D && ./Allrun        # ends with the verification report
./convergence.sh                       # optional: 3-level convergence study
cd ../pulse2D && ./Allrun
```

Each tutorial prints a PASS/FAIL verification summary against its
analytic reference; details and thresholds are documented in the
tutorial headers and in PCWE_DEV.md section 7 / appendix C.

## Status

M0 + M1 complete (2026-11-29): solver, absorbing BC, sponge layer,
1D/2D pulse verification all passing; spatial order 2.06, wave speed
error 0.02 %, energy plateau spread 2.4e-4. See PCWE_DEV.md appendix C
for the progress log, the v2412 implementation pitfalls and the
broadband-reflection root-cause analysis.

Next (M2): CFD->CAA source mapping (`pcweMapSources`), time
interpolation and the cylinder benchmark (CYLinCF-01 / FLOW-01).

## Performance

Production-run profiling (2026-12-07, 48 ranks, 9 M cells): per-phase step
cost, hardware utilisation and the prioritised optimisation plan are in
[docs/performance-2026-12-07.md](docs/performance-2026-12-07.md); the
read-only probes live in [tools/hwprobe](tools/hwprobe); the candidate
production dictionaries are in [config/](config/README.md).

A later, separate hardware refresh (2026-12-08; bandwidth, AMI rank
imbalance, mesh numbering, ISA) is in
[docs/performance-2026-12-08.md](docs/performance-2026-12-08.md) and
PCWE_DEV.md §18. It does not revise the 2026-12-07 note.
