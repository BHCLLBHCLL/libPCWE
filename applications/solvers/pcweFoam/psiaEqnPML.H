// Split-field PML equations (PCWE_DEV.md section 14)
//
//   (d2/dt2 + sigma_i d/dt) psi_i = c0^2 d2(psi)/dx_i^2
//
// Integrated with the *explicit* leapfrog update and a manually managed
// history level (the OpenFOAM old-time bookkeeping is not available for
// the auxiliary fields without registering them in the time loop):
//
//   psi_i^{n+1} = 2 psi_i^n - psi_i^{n-1}
//               + dt^2 [ c0^2 d2(psi^n)/dx_i^2
//                        - sigma_i (psi_i^n - psi_i^{n-1})/dt ]
//
// Requires a fixed time step (adjustTimeStep must be off).

volScalarField& X = psiaXPsl();
volScalarField& Y = psiaYPsl();
volScalarField& Z = psiaZPsl();
volScalarField& Xold = psiaXOldPsl();
volScalarField& Yold = psiaYOldPsl();
volScalarField& Zold = psiaZOldPsl();

const volScalarField& sigmaX = sigmaXPsl();
const volScalarField& sigmaY = sigmaYPsl();
const volScalarField& sigmaZ = sigmaZPsl();

const dimensionedScalar dtS("dt", dimTime, runTime.deltaTValue());
const dimensionedScalar dt2S("dt2", sqr(dimTime), sqr(runTime.deltaTValue()));

// directional second derivatives of the total field at time n
const volScalarField lapX(fvc::laplacian(diagXPsl(), psia));
const volScalarField lapY(fvc::laplacian(diagYPsl(), psia));
const volScalarField lapZ(fvc::laplacian(diagZPsl(), psia));

// new time level
volScalarField Xnew
(
    "psiaXNew",
    2.0*X - Xold
  + dt2S*sqr(c0)*lapX
  - sigmaX*dtS*(X - Xold)
  + dt2S*source          // volumetric source enters the total field
);

volScalarField Ynew
(
    "psiaYNew",
    2.0*Y - Yold
  + dt2S*sqr(c0)*lapY
  - sigmaY*dtS*(Y - Yold)
);

volScalarField Znew
(
    "psiaZNew",
    2.0*Z - Zold
  + dt2S*sqr(c0)*lapZ
  - sigmaZ*dtS*(Z - Zold)
);

// rotate the history levels (zero-order extrapolation at the boundaries)
Xold == X;
Yold == Y;
Zold == Z;

X == Xnew;
Y == Ynew;
Z == Znew;

psia == X + Y + Z;
psia.correctBoundaryConditions();
