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
    Frequency-domain PCWE potential for a uniform medium:

        (-omega^2 - c0^2 laplacian) Psi = S,     psi = Re[Psi e^{i omega t}]

    Two modes:

    - default: real Helmholtz solve with GAMG (Dirichlet walls);
    - \c harmonic { rigidWalls true; }: rigid (Neumann) walls, solved
      matrix-free with a complex BiCGStab (the real GAMG path fails on the
      pure Neumann operator).  Finite impedance terminations are not
      supported yet.

    The source is a compact Gaussian (\c sinusoidalSphere parameters).  The
    pressure amplitude is \c paMag = rho0*omega*|Psi|.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

using namespace Foam;

namespace
{
    typedef std::complex<double> cplx;

    //- Bilinear (unconjugated) inner product, as used by BiCG
    cplx dot(const std::vector<cplx>& a, const std::vector<cplx>& b)
    {
        cplx s(0, 0);
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            s += a[i]*b[i];
        }
        return s;
    }
}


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

    Info<< "pcweHarmonicFoam: f = " << f << " Hz, k = " << omega/c0 << endl;

    // Source (real part); S is stored as a volScalarField for convenience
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

    const label nCells = mesh.nCells();
    const scalarField& V = mesh.V();
    const scalar k2 = sqr(omega/c0);

    std::vector<cplx> psi(nCells, cplx(0, 0));

    if (hdict.getOrDefault<bool>("rigidWalls", false))
    {
        // ----------------------------------------------------------------
        // Complex matrix-free Helmholtz with rigid (Neumann) walls
        // ----------------------------------------------------------------
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& magSf = mesh.magSf().primitiveField();
        const surfaceScalarField& dc = mesh.deltaCoeffs();

        auto applyM = [&](const std::vector<cplx>& x, std::vector<cplx>& y)
        {
            y.assign(nCells, cplx(0, 0));

            forAll(nei, facei)
            {
                const label P = own[facei];
                const label N = nei[facei];
                const cplx w = magSf[facei]*dc[facei]*(x[N] - x[P]);

                y[P] += w;
                y[N] -= w;
            }

            for (label celli = 0; celli < nCells; ++celli)
            {
                y[celli] = y[celli]/V[celli] + k2*x[celli];
            }
        };

        std::vector<cplx> b(nCells);
        for (label celli = 0; celli < nCells; ++celli)
        {
            b[celli] = cplx(-Sr[celli]/sqr(c0), 0.0);
        }

        // diagonal preconditioner
        std::vector<cplx> diag(nCells, cplx(0, 0));
        {
            std::vector<cplx> e(nCells, cplx(0, 0));
            std::vector<cplx> col(nCells, cplx(0, 0));

            for (label celli = 0; celli < nCells; ++celli)
            {
                e[celli] = 1.0;
                applyM(e, col);
                diag[celli] = col[celli];
                e[celli] = 0.0;
            }
        }

        std::vector<cplx> r(b), rhat(b), p(nCells, cplx(0, 0)),
            v(nCells, cplx(0, 0)), s(nCells, cplx(0, 0)), t(nCells, cplx(0, 0));

        cplx rho(1, 0), alpha(1, 0), omg(1, 0);

        const label maxIter(hdict.getOrDefault<label>("iterations", 500));
        const scalar tol(hdict.getOrDefault<scalar>("tolerance", 1e-10));

        scalar res = 1;
        label iter = 0;

        for (; iter < maxIter; ++iter)
        {
            const cplx rhoNew = dot(rhat, r);
            const cplx beta = (rhoNew/rho)*(alpha/omg);

            for (label celli = 0; celli < nCells; ++celli)
            {
                p[celli] = r[celli] + beta*(p[celli] - omg*v[celli]);
            }

            applyM(p, v);

            alpha = rhoNew/dot(rhat, v);

            for (label celli = 0; celli < nCells; ++celli)
            {
                s[celli] = r[celli] - alpha*v[celli];
            }

            applyM(s, t);

            const cplx tt = dot(t, t);
            omg = (mag(tt) > VSMALL) ? dot(t, s)/tt : cplx(1, 0);

            for (label celli = 0; celli < nCells; ++celli)
            {
                psi[celli] += alpha*p[celli] + omg*s[celli];
                r[celli] = s[celli] - omg*t[celli];
            }

            rho = rhoNew;
            res = std::sqrt(std::norm(dot(r, r)))/std::sqrt(std::norm(dot(b, b)));

            if (res < tol)
            {
                ++iter;
                break;
            }
        }

        Info<< "BiCGStab: iterations " << iter << ", relative residual "
            << res << endl;
    }
    else
    {
        // ----------------------------------------------------------------
        // Real Helmholtz solve (GAMG), Dirichlet/rigid walls
        // ----------------------------------------------------------------
        volScalarField psiaRe
        (
            IOobject("psiaRe", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
            mesh
        );

        const dimensionedScalar k2d("k2", dimless/sqr(dimLength), k2);
        const dimensionedScalar c02("c02", sqr(dimVelocity), sqr(c0));

        fvScalarMatrix eqn
        (
            - fvm::laplacian(psiaRe) - fvm::Sp(k2d, psiaRe)
           == Sr/c02
        );
        eqn.solve();

        psi.assign(nCells, cplx(0, 0));
        for (label celli = 0; celli < nCells; ++celli)
        {
            psi[celli] = cplx(psiaRe[celli], 0.0);
        }
    }

    volScalarField psiaRe
    (
        IOobject("psiaRe", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar("psiaRe", dimensionSet(0, 2, -1, 0, 0, 0, 0), Zero)
    );
    volScalarField psiaIm
    (
        IOobject("psiaIm", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar("psiaIm", dimensionSet(0, 2, -1, 0, 0, 0, 0), Zero)
    );
    volScalarField paMag
    (
        IOobject("paMag", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar("paMag", dimensionSet(1, -1, -2, 0, 0, 0, 0), Zero)
    );

    for (label celli = 0; celli < nCells; ++celli)
    {
        psiaRe[celli] = psi[celli].real();
        psiaIm[celli] = psi[celli].imag();
        paMag[celli] = rho0*omega*std::abs(psi[celli]);
    }

    Info<< "paMag max = " << gMax(paMag.primitiveField()) << endl;

    ++runTime;
    runTime.write();
    return 0;
}
