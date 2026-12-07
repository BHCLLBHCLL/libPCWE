# sources2D — dipole / quadrupole source construction

A 60x60 uniform box (1 m x 1 m x 1 cm) with a compact analytic source at the
centre, run for two flow steps by `pcweFoam` with `source::writeSource true`.

`check.py` reads `0.002/sourceTerm` and verifies:

| type | moments | mirror symmetry |
|---|---|---|
| dipole | m0 = 0, m1 along `separation` != 0, m1 across = 0 | odd under x -> 1-x |
| quadrupole | m0 = m1 = 0 | odd under x -> 1-x |

Source definition:

    dipole:     g(x - d1) - g(x + d1)
    quadrupole: g(x + d1 + d2) - g(x + d1 - d2)
                - g(x - d1 + d2) + g(x - d1 - d2)
    g = exp(-|x - x0|^2 / (2 sigma^2)),  d1 = separation/2, d2 = separation2/2
    source = amplitude * ramp * sin(2 pi frequency t) * shape

The source field is sampled at the old time level t^n (the leapfrog evaluates
the wave operator there), so the value written in time directory t^{n+1} is
S(t^n); the check therefore uses the second written step.
