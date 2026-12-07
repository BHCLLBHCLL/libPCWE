# pcweImpedance — locally reacting resistive impedance

The boundary condition enforces

    p_a = Z u_n,a

with `p_a = rho0 dpsi/dt`, `u_n,a = -dpsi/dn`, i.e.

    dpsi/dn = -(rho0/Z) dpsi/dt.

It is implemented as the implicit characteristic (mixed) condition of
`advectiveFvPatchField` with the effective wave speed

    w = Z/rho0,

so the reflection coefficient is the physical one

    r = (Z - rho0 c0)/(Z + rho0 c0).

`Z = rho0 c0` reproduces the non-reflecting `pcweAdvective` condition,
`Z -> infinity` a hard wall and `Z -> 0` a pressure-release surface.

## Usage

    right
    {
        type        pcweImpedance;
        rho0        1.206;
        impedance   413.7;     // specific acoustic resistance [kg m^-2 s^-1]
        value       uniform 0;
    }

## Verification

`impedanceReflection.py` builds a 1D tube: domain [-1.5, 1.5], one-sided
PML on the low side, `pcweImpedance` on the right wall, compact source at
x = -0.3, 61 probes between x = 0.05 and 0.95.  The steady field is fitted
as `Pi exp(-ikx) + Pr exp(+ikx)` and compared with the theory.

| f (Hz) | Z/Z0 | R (measured) | R (theory) | fit residual |
|---:|---:|---:|---:|---:|
| 500  | 1 | 9.43e-04 | 0     | 6.6e-06 |
| 2000 | 1 | 3.79e-03 | 0     | 1.2e-04 |
| 500  | 2 | 3.333e-01 | 3.333e-01 | 2.3e-05 |
| 2000 | 2 | 3.334e-01 | 3.333e-01 | 1.2e-04 |

```sh
./runImpedanceTest.sh 500 1.0 0.01
```

takes about 90 s and is therefore kept out of `tests/runPcweTests.sh`.

> History: a first implementation as an explicit `fixedGradient` condition
> (gradient from the previous time levels) diverged (SIGFPE) at CFL 0.4.
> The mixed/implicit form above is stable and matches the theory.
