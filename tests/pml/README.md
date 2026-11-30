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
