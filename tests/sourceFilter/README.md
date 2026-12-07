# sourceFilter — conservative source low-pass

A high-wavenumber source (near-Nyquist) is run with 0 and 20 Laplacian
smoothing passes on the source field.  The filter must attenuate the peak
while preserving the volume integral.

## Definition

`source::filterPasses N` (default 0) applies, N times,

    S <- S + alpha*laplacian(S),   alpha = 0.05*cbrt(V)^2,

to a copy of the source whose boundary values are set to the adjacent cell
values (no boundary flux, hence integral preserving).

## Observed (2026-12-08)

1D, 3000 cells, source `manufactured1D` with k dx = 2:

| passes | max|S| | integral |
|---:|---:|---:|
| 0  | 3.985e+06 | 2.2753e-04 |
| 20 | 6.242e+05 | 2.2753e-04 |

peak reduced 6.4x, integral unchanged (relative 6e-10).  The attenuation
per pass is modest; use more passes (e.g. 100) for strong low-passing.

## Run

    python3 sourceFilterCheck.py     # about 5 s

## Spectral response (20 passes)

The gain (peak of the filtered source over the unfiltered one) for a
single-wavenumber manufactured source:

| kx | k dx | gain |
|---:|---:|---:|
| 100  | 0.10 | 0.955 |
| 300  | 0.30 | 0.693 |
| 600  | 0.60 | 0.568 |
| 1000 | 1.00 | 0.310 |
| 2000 | 2.00 | 0.157 |

So the filter behaves as a low-pass with the cutoff set by the number of
passes; at the near-Nyquist mode (k dx = 2) 20 passes remove about 84% of
the peak.  Run `spectrum.py` for the table (also T17).
