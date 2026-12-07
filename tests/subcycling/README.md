# subcycling — acoustic sub-steps inside one flow step (D3-1)

`pcweInSitu { subCycles N; protectFields (U p phi); }` makes the in-situ
acoustics take N sub-steps of dt/N inside each flow step.

## Mechanism

- the flow fields are checked out of the object registry during the
  sub-cycles, so the repeated `storeOldTimes` of `++runTime` does not
  shift their history (they are checked in again afterwards);
- the acoustic leapfrog history is saved and restored around every
  sub-step through `pcweSolver::setHistory(psi^n, psi^{n-1})`;
- `Time::subCycle(n)` / `Time::endSubCycle()` manage the time bookkeeping.

## Verification (2026-12-08)

coupledCavity, N = 1/2/4/8, five flow steps:

| quantity | result |
|---|---|
| flow pressure p | **bit-identical** to N = 1 (rel diff 0.0) |
| acoustic psia differences | d(1,2)=2.59e-6, d(2,4)=1.33e-7, d(4,8)=6.79e-8 |

i.e. the flow is untouched and the sub-stepped acoustics converges as N
grows (the baseline N = 1 is the coarsest).

## Run

    python3 checkSubcycling.py      # about 10 s (T20)
