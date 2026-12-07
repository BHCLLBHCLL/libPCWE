# variableRho — generalised PCWE (variable density)

When `0/rho` is present the solver uses the generalised potential

    u = -(1/rho) grad(psi),   p = psi_t,
    (1/(rho c^2)) psi_tt = div( (1/rho) grad(psi) ),

i.e. the conservative form

    psi_tt = rho c^2 div( (1/rho) grad(psi) ).

The variable-coefficient Laplacian uses **harmonic-mean** face coefficients,
so the flux `(1/rho) dpsi/dn` is continuous at a sharp density jump (the
correct interface condition).  The split-field PML is not implemented in
this mode (the solver aborts with a message); use impedance boundaries.

## Verification

1D tube [0,3], rho = 1.2 (x < 2.0) / 0.6 (x > 2.0), c = 343 (uniform),
matched impedance ends (`pcweImpedance`, Z = rho c on each side), Gaussian
source at x = 0.5, f = 1 kHz.  The field in the left medium is fitted as
`Pi exp(-ikx) + Pr exp(+ikx)`; theory

    r = (Z2 - Z1)/(Z2 + Z1) = (205.8 - 411.6)/(205.8 + 411.6) = -1/3.

Observed (2026-12-08): **R = 0.3341** (theory 0.3333), fit residual 5.2e-3.

At 500 Hz the same setup gives R = 0.283 (-15%): the source near field
(0.15 m from the first probe at lambda/2pi = 0.11 m) contaminates the
two-wave fit, so the regression uses 1 kHz.

## Run

    ./runVariableRhoTest.sh      # about two minutes (T15)

The `rho` field is written by `variableRhoReflection.py`.
