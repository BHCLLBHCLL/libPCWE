# harmonicTube — frequency-domain (Helmholtz) cavity

`pcweHarmonicFoam` solves, for a uniform medium and **real** boundaries,

    (-omega^2 - c0^2 laplacian) Psi = S,     psi = Psi sin(omega t)

i.e.

    laplacian(Psi) + k^2 Psi = -S/c0^2,     k = omega/c0,

with a compact Gaussian source (`sinusoidalSphere` parameters) and writes
`paMag = rho0*omega*|Psi|`.  The linear system is solved with GAMG.

## Verification (2026-12-08)

1D cavity [0,1] with Dirichlet walls, f = 100 Hz (k = 1.83, well below the
first resonance), Gaussian source at x = 0.5, 500 cells.

Eigenfunction expansion: `Psi = sum a_n sin(n pi x/L)`,
`a_n = -S_n/(c0^2 (k^2 - k_n^2))`, compared with the numerical `paMag`:

| x | paMag | theory | error |
|---:|---:|---:|---:|
| 0.20 | 5.1555e-04 | 5.1554e-04 | +0.00 % |
| 0.35 | 8.6279e-04 | 8.6278e-04 | +0.00 % |
| 0.80 | 5.2049e-04 | 5.2049e-04 | +0.00 % |

## Scope and limitations

- Verified for **Dirichlet (rigid-pressure-release) walls** and
  off-resonance frequencies where GAMG converges reliably.  A zero-gradient
  (rigid, Neumann) case and larger k triggered a GAMG floating-point
  failure, so those are not claimed.
- **Absorbing terminations are not supported yet**: the impedance condition
  couples the real and imaginary parts, and the fixed-point iteration on
  that pair was found to diverge for the Helmholtz operator.  A complex
  (block) solver is future work.
- The source is a single Gaussian; arbitrary source fields are not yet read.

## Run

    blockMesh && pcweHarmonicFoam && python3 check.py     # about 1 s

This is T14 in `tests/runPcweTests.sh`.
