// Update the source term according to pcweProperties::source
if (sourceType == "field")
{
    // Mapped snapshots + Lagrange time interpolation (M2)
    source == sourceInterp->value(runTime.timeOutputValue());

    // Cosine start-up ramp (C8 review item): fade the source in over
    // 'rampTime' seconds starting at the first snapshot, which suppresses
    // the step-on transient that otherwise dominates the first few ms.
    const scalar rampT(max(sourceRamp, scalar(0)));

    if (rampT > 0)
    {
        const scalar tau
        (
            (runTime.value() - sourceInterp->tFirst())/rampT
        );

        if (tau < 1)
        {
            const scalar f
            (
                (tau <= 0)
              ? 0
              : 0.5*(1 - Foam::cos(constant::mathematical::pi*tau))
            );

            source *= f;
        }
    }
}
else if (sourceType == "sinusoidalSphere")
{
    const scalar t = runTime.value();
    const scalar f = sourceFrequency;
    const scalar A = sourceAmplitude;

    const vectorField& Cc = mesh.C().field();
    scalarField& s = source.primitiveFieldRef();

    // Smooth temporal ramp (default: 2 periods)
    scalar rampTime = sourceRamp;
    if (rampTime < 0)
    {
        rampTime = (f > 0) ? 2.0/f : 0;
    }
    const scalar ramp = (t < rampTime) ? sqr(t/rampTime) : 1.0;

    forAll(Cc, celli)
    {
        const scalar r2(magSqr(Cc[celli] - sourceOrigin));

        s[celli] =
            (t <= sourceDuration && sourceSigma > 0)
          ? A*ramp
           *Foam::sin(2*constant::mathematical::pi*f*t)
           *Foam::exp(-0.5*r2/(sourceSigma*sourceSigma))
          : 0;
    }

    source.correctBoundaryConditions();
}
// "none": source remains zero

// ------------------------------------------------------------------ //
// PCWE wave equation for the acoustic scalar potential (eq. 1.2)
//
//   d2(psia)/dt2 - c0^2 laplacian(psia) = source
//
// fvm::d2dt2 (EulerD2dt2Scheme) + explicit Laplacian == leapfrog:
// second order in time, non-dissipative.
// ------------------------------------------------------------------ //

if (usePML)
{
    #include "psiaEqnPML.H"
}
else
{
    // Convective correction for a steady mean flow (PCWE_DEV.md 4.4):
    //   C = 2 Ubar.grad(dpsi/dt) + Ubar.grad(Ubar.grad(psi))
    //
    // The matrix is assembled FIRST: constructing fvm::d2dt2 triggers the
    // (lazy) old-time store, so afterwards
    //     psia.oldTime()          == psi^n
    //     psia.oldTime().oldTime() == psi^(n-1)
    // and the centred time derivative is (oldTime - oldTime.oldTime)/dt.
    // Calling fvc::ddt() before the matrix construction returns zero,
    // because the store has already copied the current value into old.
    fvScalarMatrix psiaEqn
    (
        fvm::d2dt2(psia)
      - sqr(c0)*fvc::laplacian(psia)
     ==
        source + fvOptions.d2dt2(psia)
    );

    if (UbarPtr.valid())
    {
        const volScalarField& psiN = psia.oldTime();
        const volScalarField& psiNm1 = psia.oldTime().oldTime();

        const volScalarField dpsidt
        (
            "dpsidt",
            (psiN - psiNm1)/runTime.deltaT()
        );

        const volScalarField gradPsi("gradPsi", Ubar & fvc::grad(psia));

        if (convectionScheme == "plain")
        {
            convCorrection =
                2.0*(Ubar & fvc::grad(dpsidt))
              + (Ubar & fvc::grad(gradPsi));
        }
        else
        {
            // Skew-symmetric form (PCWE_DEV.md 4.4):
            //   U.grad(q) -> 0.5[(U.grad)q + div(U q)]
            // Conservative for non-uniform U and avoids anti-diffusion.
            // NOTE: the divergence is taken from the face flux directly
            // (fvc::div of a surfaceScalarField); the two-argument
            // fvc::div(phi, q) would require a div(phiConv,q) entry in
            // fvSchemes, which user cases do not have.
            convCorrection =
                2.0*0.5
               *(
                    (Ubar & fvc::grad(dpsidt))
                  + fvc::div(phiConv*fvc::interpolate(dpsidt))
                )
              + 0.5
               *(
                    (Ubar & fvc::grad(gradPsi))
                  + fvc::div(phiConv*fvc::interpolate(gradPsi))
                );
        }

        psiaEqn += convCorrection;
    }

    psiaEqn.solve();
}
