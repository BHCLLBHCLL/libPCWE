# validation — fail-fast input checks

`pcweSolver` now rejects invalid inputs at construction:

- `c0 <= 0`,
- `rho0 <= 0`,
- `maxAcousticCo` outside (0, 1],

each with a `FatalErrorInFunction` naming the offending value.  The PML
`sigmaMax`/`reflection` entry is already validated in `initialisePML`.

`checkValidation.py` builds a minimal 1D case, runs it with `c0 = -1` (must
abort with "c0 must be positive") and with `c0 = 1` (must complete).

This is T21 in `tests/runPcweTests.sh`.
