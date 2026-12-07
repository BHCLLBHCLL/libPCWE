# harmonicRigid — frequency-domain cavity with rigid (Neumann) walls

`harmonic { rigidWalls true; }` switches `pcweHarmonicFoam` to the
matrix-free complex BiCGStab path with rigid walls.  The real GAMG path
cannot handle the pure Neumann Helmholtz operator, while the BiCGStab
(with a diagonal preconditioner) converges in a few hundred iterations.

## Verification (2026-12-08)

1D cavity [0,1], f = 100 Hz (k = 1.83, off resonance), Gaussian source at
x = 0.5, 500 cells.  Cosine eigenfunction expansion
`Psi = sum a_n cos(n pi x/L)`, `a_0 = -S_0/(c0^2 k^2)`,
`a_n = -S_n/(c0^2 (k^2 - k_n^2))`:

| x | paMag | theory | error |
|---:|---:|---:|---:|
| 0.20 | 1.037516e-03 | 1.037514e-03 | +0.00 % |
| 0.35 | 8.911739e-04 | 8.911720e-04 | +0.00 % |
| 0.80 | 1.036058e-03 | 1.036056e-03 | +0.00 % |

BiCGStab: 258 iterations, relative residual 1.2e-13.

## Limitations

- **Finite impedance terminations are not supported**: the complex Robin
  boundary coupling was implemented but the BiCGStab stagnates (residual
  ~0.3) for Z = rho0*c0; the cause is under investigation.  Only rigid
  (Neumann) and Dirichlet (GAMG path) walls are verified.
- Uniform c0 only; variable c/rho are not available in this solver.

## Run

    ./Allrun        # about 2 s (T16)
