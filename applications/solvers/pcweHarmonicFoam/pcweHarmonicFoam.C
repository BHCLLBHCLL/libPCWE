/*---------------------------------------------------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM        |
|  \\    /   O peration     |                                                 |
|   \\  /    A nd           | www.openfoam.com                                |
|    \\/     M anipulation  |                                                 |
-------------------------------------------------------------------------------
License
    This file is part of libPCWE (GPL-3.0-or-later).

Application
    pcweHarmonicFoam

Description
    Frequency-domain PCWE potential for a uniform medium with **real**
    (rigid / Dirichlet) boundaries:

        (-omega^2 - c0^2 laplacian) Psi = S,     psi = Psi sin(omega t)

    i.e. the Helmholtz equation

        laplacian(Psi) + k^2 Psi = -S/c0^2,    k = omega/c0.

    The source is a compact Gaussian (`sinusoidalSphere` parameters).  The
    pressure amplitude is `paMag = rho0*omega*|Psi|`.

    Absorbing (impedance) terminations need the complex boundary coupling
    and are not part of this version: the fixed-point iteration on the
    real/imaginary pair was found to diverge for the Helmholtz operator.
    Rigid-wall cavities, enclosures and off-resonance driven responses are
    supported.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const IOdictionary props
    (
        IOobject
        (
            "pcweProperties", runTime.constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        )
    );

    const scalar c0(props.get<scalar>("c0"));
    const scalar rho0(props.get<scalar>("rho0"));
    const dictionary hdict(props.subDict("harmonic"));
    const scalar f(hdict.get<scalar>("frequency"));
    const scalar omega(2.0*constant::mathematical::pi*f);

    const dictionary sdict(props.subDict("source"));
    const scalar amp(sdict.get<scalar>("amplitude"));
    const vector origin(sdict.get<vector>("origin"));
    const scalar sigma(sdict.get<scalar>("sigma"));

    Info<< "pcweHarmonicFoam: f = " << f << " Hz, omega = " << omega
        << ", k = " << omega/c0 << endl;

    volScalarField psiaRe
    (
        IOobject("psiaRe", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );

    volScalarField Sr
    (
        IOobject("Sr", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("Sr", dimArea/pow3(dimTime), Zero)
    );

    forAll(Sr, celli)
    {
        Sr[celli] = amp*Foam::exp(-magSqr(mesh.C()[celli] - origin)/(2.0*sqr(sigma)));
    }
    Sr.correctBoundaryConditions();

    const dimensionedScalar k2("k2", dimless/sqr(dimLength), sqr(omega/c0));
    const dimensionedScalar c02("c02", sqr(dimVelocity), sqr(c0));

    fvScalarMatrix eqn
    (
        - fvm::laplacian(psiaRe) - fvm::Sp(k2, psiaRe)
       == Sr/c02
    );
    eqn.solve();

    volScalarField paMag
    (
        IOobject("paMag", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        omega*rho0*mag(psiaRe)
    );

    Info<< "paMag max = " << gMax(paMag.primitiveField()) << endl;

    ++runTime;
    runTime.write();
    return 0;
}
