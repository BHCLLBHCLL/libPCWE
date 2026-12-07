# PML reflection measurement (R(f))

`pmlReflection.py` measures the reflection coefficient of the split-field PML
over a frequency band on a 1D case, using a multi-probe least-squares
decomposition:

- 1D domain (3 m, dx = 1 mm, c0 = 343 m/s), PML at both ends,
- centred sinusoidal source, 101 probes along the axis (10 mm spacing),
- steady state -> FFT at f -> fit p(x) = Pi exp(-ikx) + Pr exp(+ikx) over a
  window of ~1.5 lambda, R = |Pr|/|Pi|.

The fit residual and the condition number are reported: a large residual
means the free-field window crossed into the PML, an ill-conditioned matrix
means the probe spacing is too coarse for the wavelength (this is what made
an earlier two-probe measurement report 33% at 20 kHz when the true value
is 1.7%).

Usage (OpenFOAM environment and libPCWE required):

```sh
source $WM_PROJECT_DIR/etc/bashrc
export PATH=<repo>/platforms/bin:$PATH
export LD_LIBRARY_PATH=<repo>/platforms/lib:$LD_LIBRARY_PATH
python3 pmlReflection.py
```

Results are written to stdout; the case is created in /tmp/pml_rf2.

## Split-field formulation (2026-12-08)

The solver now implements the classical split-field PML

    d2psi_x/dt2 + 2 sigma_x dpsi_x/dt + sigma_x^2 psi_x = c0^2 d2psi/dx2
    psi = psi_x + psi_y + psi_z

instead of the legacy first-order damping layer (`psi_x_tt = ... - sigma_x
dpsi_x/dt`), which dropped the factor 2 and the sigma^2 term.  The
formulation is selected by

    pml { formulation splitField; }   // default; "damping" restores the old form

Thin-layer comparison (L = 0.15 m = 150 cells, dx = 1 mm, c0 = 343 m/s,
quadratic profile):

| f (Hz) | legacy `damping` (sigmaMax 4000) | `splitField` (4000) | `splitField` (20000) |
|---:|---:|---:|---:|
| 500  | 37.3 % | **5.5 %** | 65 % |
| 2000 | 55.9 % | 29.6 % | **3.2 %** |
| 8000 | 55.0 % | 30.9 % | - |

The optimum sigmaMax depends on the frequency band and on L/lambda: a thin
layer (0.15 m is 0.22 lambda at 500 Hz) cannot absorb the lowest frequencies
whatever sigma is, while higher frequencies need a larger sigmaMax.  For a
production 3D layer use L >= 0.5 lambda_min and pick sigmaMax for the target
band (e.g. 20000 for L = 0.15 m around 2 kHz, 4000 for 500 Hz).  The 0.9 m
layer reported in PCWE_DEV D2 keeps R < 1 % from 500 Hz to 20 kHz.

## One-sided layers

`pml { side low|high|both; }` restricts the layer to one side of each
direction (default `both`).  This is useful for impedance/anechoic test
setups and for open domains with a wall on one side.  Smoke test with
`side low`, L = 0.15 m, sigmaMax = 4000: the solver reports
`max sigma = (3973, 0, 0)` and 150 layer cells, i.e. only the low side is
absorbing.

## Quick check

```sh
./runPmlTest.sh 2000 0.15 20000 0.05
```

runs one case and exits non-zero if R exceeds the threshold (this takes about
a minute, so it is not part of `tests/runPcweTests.sh`).

## Target reflection (auto sigmaMax)

`pml { reflection 1e-3; }` (instead of `sigmaMax`) computes

    sigmaMax = -(m+1) c ln(R0) / (2 L)

from the polynomial profile order m.  Example: L = 0.15 m, quadratic,
R0 = 1e-3 at 2 kHz gives sigmaMax ~ 23700 and a measured R = 4.7 %
(residual 1.2e-4).  The thin layer still limits the low-frequency
absorption (0.22 lambda at 500 Hz); for production use L >= 0.5 lambda_min
or a frequency-dependent sigmaMax.
