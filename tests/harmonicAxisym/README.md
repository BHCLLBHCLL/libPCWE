# harmonicAxisym — axisymmetric (2.5D) Helmholtz

`harmonic { axisymmetric true; }` switches the harmonic solver to the
axisymmetric (m = 0) operator

    L psi = [ sum_faces r_f Sf . grad(psi) ] / (r_c V)

implemented on a 2D (r, z) mesh (the axis at r = 0 is a zero-gradient
patch, whose r-weighted faces contribute nothing).

## Verification (2026-12-08)

Manufactured solution

    psi = J0(kr r) cos(kz z),   kr = j(1,1)/R = 38.317, kz = pi/H = 15.708,

which satisfies the rigid-wall conditions (J1(kr R) = 0, cos'(kz H) = 0)
and is driven by the source `S = c0^2 (kr^2 + kz^2 - k^2) psi` at
f = 3390.6 Hz (k = 1.5 sqrt(kr^2 + kz^2)).

Domain 0.1 x 0.2 m, 50 x 80 cells:

    relative L2 error of paMag = 3.5e-04   (BiCGStab 156 iterations,
                                            residual 9e-13)

## Limitations

- m = 0 only (no azimuthal modes);
- rigid walls only in this mode (the impedance/dense path is Cartesian);
- uniform c0/rho0.

## Run

    ./Allrun        # about 1 s (T19)
