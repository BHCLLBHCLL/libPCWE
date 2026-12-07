# libPCWE

Perturbed Convective Wave Equation (PCWE) hybrid aeroacoustics for OpenFOAM-v2412.

Solves the second-order convective wave equation for the acoustic scalar
potential `psia` driven by incompressible flow pressure sources:

```
(1/c0^2) D2(psia)/Dt2 - laplacian(psia) = -(1/(rho0*c0^2)) Dp_ic/Dt

p_a = rho0*D(psia)/Dt,   u_a = -grad(psia),   rho_a = p_a/c0^2
```

Documentation: the development strategy, the openCFS comparison and the
progress/verification records live in PCWE_DEV.md and
docs/pcwe-vs-opencfs-2026-12-07.md (Chinese).

## Capabilities

### Time domain (pcweFoam / pimplePcweFoam)

- full convective operator: `(U.grad U).grad(psi)` with
  `flowFormulation standard|withDivergence` (1D/2D MMS, second order);
- split-field (Berenger) PML with one-sided layers (`pml { side low|high|both; }`)
  and target-reflection auto `sigmaMax` (`pml { reflection 1e-3; }`);
- impedance boundary `pcweImpedance` (mixed characteristic form, w = Z/rho0);
- optional variable sound speed (`0/c`) and generalised variable density
  (`0/rho`, conservation form with harmonic-mean face coefficients);
- sources: field snapshots, `sinusoidalSphere`, `dipole`, `quadrupole`,
  `manufactured1D/2D`; conservative source mapping and a conservative
  Laplacian source filter (`source { filterPasses N; }`);
- acoustic sub-cycling per flow step
  (`pcweInSitu { subCycles N; protectFields (U p phi); }`);
- restart continuity: `<field>_0` history and the PML layer state are restored.

### Frequency domain (pcweHarmonicFoam)

- Helmholtz solver with Dirichlet (GAMG), rigid (matrix-free complex
  BiCGStab) and finite impedance (dense complex LU, <= 20000 cells) walls;
- axisymmetric (2.5D) m = 0 operator.

## Layout

```
src/libPCWE/                 library: pcweAdvective, pcweImpedance, pcweSponge,
                             pcweSolver, pcweCoupler, pcweInSitu
applications/solvers/pcweFoam          time-domain PCWE solver
applications/solvers/pimplePcweFoam    in-situ coupled flow + acoustics
applications/solvers/pcweHarmonicFoam  frequency-domain (Helmholtz) solver
applications/utilities/pcweMapSources  CFD -> CAA source mapping
tests/                       regression tests + dedicated verification cases
tutorials/                   pulse1D/2D, coupledCavity, fanGraded ...
```

## Build

```sh
source /path/to/OpenFOAM-v2412/etc/bashrc
./Allwmake
```

By default the products are installed into the repository tree
(`platforms/lib/libPCWE.so`, `platforms/bin/*`) which is sandbox/CI friendly.
Set `LIBPCWE_LOCAL_INSTALL=0` to install into `$WM_PROJECT_USER_DIR` instead.

## Tests

```sh
./tests/runPcweTests.sh        # T1-T21, about 6 minutes, exits non-zero on failure
```

Coverage: sponge, PML (manual/auto sigma), sources and MMS, source mapping
and filtering, restart, dipole directivity, generalised density, harmonic
Dirichlet/rigid/impedance cavities, 2.5D and sub-cycling.  The independent
slow checks (PML reflection sweeps, impedance tube, 3D monopole, 2D dipole,
variable c/rho) live in the corresponding `tests/*/` directories with their
own READMEs.

## Status

The roadmap of docs/pcwe-vs-opencfs-2026-12-07.md is implemented and
verified except for four research-grade items (CFS-PML, Nitsche/mortar
conservative interfaces - which live on the flow-solver AMI side -
high-order dispersion and the Lighthill tensor source).  Sections 5.1,
4.7.1 and 7 of that document list the evidence and the recorded failure
paths.
