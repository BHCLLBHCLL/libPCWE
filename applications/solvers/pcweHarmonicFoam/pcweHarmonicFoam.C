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

    Modes:

    - default: real Helmholtz solve with GAMG (Dirichlet walls);
    - \c harmonic { rigidWalls true; }: rigid (Neumann) walls, matrix-free
      complex BiCGStab;
    - \c harmonic { impedance Z; }: finite impedance (Robin) walls
      \c dPsi/dn = -(i omega rho0 / Z) Psi, solved with a dense complex LU
      (LAPACK zgesv) for small cases; Z = rho0*c0 is matched.

    The source is a compact Gaussian.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include <cmath>
#include <complex>
#include <vector>

extern "C" void zgesv_
(
    const int*, const int*, std::complex<double>*, const int*,
    int*, std::complex<double>*, const int*, int*
);

using namespace Foam;

namespace
{
    typedef std::complex<double> cplx;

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
    const word sourceType(sdict.getOrDefault<word>("type", "sinusoidalSphere"));
    const bool lighthill(sourceType == "lighthill");

    const scalar amp(lighthill ? 0 : sdict.get<scalar>("amplitude"));
    const vector origin(lighthill ? vector::zero : sdict.get<vector>("origin"));
    const scalar sigma(lighthill ? 1 : sdict.get<scalar>("sigma"));

    Info<< "pcweHarmonicFoam: f = " << f << " Hz, k = " << omega/c0 << endl;

    volScalarField Sr
    (
        IOobject("Sr", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("Sr", dimArea/pow3(dimTime), Zero)
    );

    const bool axisymmetric(hdict.getOrDefault<bool>("axisymmetric", false));

    if (axisymmetric && hdict.found("kr"))
    {
        // Manufactured axisymmetric solution
        //   psi = J0(kr r) cos(kz z),  kr = first zero of J1 / R, kz = pi/H
        // driven by S = c0^2 (kr^2 + kz^2 - k^2) psi.
        const scalar kr(hdict.get<scalar>("kr"));
        const scalar kz(hdict.get<scalar>("kz"));
        const scalar kk(sqr(omega/c0));

        forAll(Sr, celli)
        {
            const scalar r = mesh.C()[celli].x();
            const scalar z = mesh.C()[celli].y();

            Sr[celli] =
                sqr(c0)*(sqr(kr) + sqr(kz) - kk)
               *std::cyl_bessel_j(0.0, kr*r)*Foam::cos(kz*z);
        }
    }
    else
    {
        forAll(Sr, celli)
        {
            Sr[celli] = amp*Foam::exp(-magSqr(mesh.C()[celli] - origin)/(2.0*sqr(sigma)));
        }
    }
    Sr.correctBoundaryConditions();

    // Lighthill tensor source: q = div(div(T)); the potential source is
    // imaginary, S_psi = -i q/(omega rho0) with psi ~ e^{i omega t}.
    autoPtr<volSymmTensorField> lighthillT;
    autoPtr<volScalarField> lighthillQ;

    if (lighthill)
    {
        lighthillT.reset
        (
            new volSymmTensorField
            (
                IOobject
                (
                    "T", runTime.timeName(), mesh,
                    IOobject::MUST_READ, IOobject::NO_WRITE
                ),
                mesh
            )
        );

        lighthillQ.reset
        (
            new volScalarField
            (
                "lighthillQ", fvc::div(fvc::div(lighthillT()))
            )
        );

        Info<< "lighthill: q max = " << gMax(mag(lighthillQ().primitiveField()))
            << endl;
    }

    const label nCells = mesh.nCells();
    const scalarField& V = mesh.V();
    const scalar k2 = sqr(omega/c0);

    const bool rigid(hdict.getOrDefault<bool>("rigidWalls", false));
    const bool impedance(hdict.found("impedance"));

    std::vector<cplx> psi(nCells, cplx(0, 0));

    if (rigid || impedance)
    {
        const scalar Z(impedance ? hdict.get<scalar>("impedance") : GREAT);

        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalarField& magSf = mesh.magSf().primitiveField();
        const surfaceScalarField& dc = mesh.deltaCoeffs();

        auto applyM = [&](const std::vector<cplx>& x, std::vector<cplx>& y)
        {
            y.assign(nCells, cplx(0, 0));

            const vectorField& Cc = mesh.C();
            const vectorField& Cf = mesh.Cf();

            forAll(nei, facei)
            {
                const label P = own[facei];
                const label N = nei[facei];
                const scalar wgt =
                    (axisymmetric ? Cf[facei].x()*magSf[facei] : magSf[facei])
                   *dc[facei];
                const cplx w = wgt*(x[N] - x[P]);

                y[P] += w;
                y[N] -= w;
            }

            if (impedance)
            {
                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& p = mesh.boundary()[patchi];

                    if (p.type() == "empty")
                    {
                        continue;
                    }

                    const scalarField& pMagSf = p.magSf();
                    const scalarField& pDc = p.deltaCoeffs();
                    const labelList& fc = p.faceCells();

                    forAll(p, i)
                    {
                        // dPsi/dn = -(i omega rho0 / Z) Psi
                        const cplx coef =
                            1.0/(1.0 + cplx(0, omega*rho0/(Z*pDc[i])));

                        y[fc[i]] += pMagSf[i]*pDc[i]*(coef - 1.0)*x[fc[i]];
                    }
                }
            }

            for (label celli = 0; celli < nCells; ++celli)
            {
                const scalar vol =
                    (axisymmetric ? V[celli]*Cc[celli].x() : V[celli]);

                y[celli] = y[celli]/vol + k2*x[celli];
            }
        };

        std::vector<cplx> b(nCells);
        for (label celli = 0; celli < nCells; ++celli)
        {
            b[celli] = cplx(-Sr[celli]/sqr(c0), 0.0);

            if (lighthill)
            {
                b[celli] += cplx(0.0, (*lighthillQ)[celli]/(omega*rho0));
            }
        }

        if (impedance)
        {
            // Dense complex LU (small cases only)
            if (nCells > 20000)
            {
                FatalErrorInFunction
                    << "dense impedance solve limited to 20000 cells (got "
                    << nCells << ")" << exit(FatalError);
            }

            std::vector<cplx> Ad(std::size_t(nCells)*nCells, cplx(0, 0));
            std::vector<cplx> e(nCells, cplx(0, 0));
            std::vector<cplx> col(nCells, cplx(0, 0));

            for (label j = 0; j < nCells; ++j)
            {
                e[j] = 1.0;
                applyM(e, col);
                for (label i = 0; i < nCells; ++i)
                {
                    Ad[i + std::size_t(j)*nCells] = col[i];
                }
                e[j] = 0.0;
            }

            int n = int(nCells);
            int nrhs = 1;
            int lda = n;
            int ldb = n;
            int info = 0;
            std::vector<int> ipiv(nCells, 0);

            zgesv_(&n, &nrhs, Ad.data(), &lda, ipiv.data(), b.data(), &ldb, &info);

            if (info != 0)
            {
                FatalErrorInFunction
                    << "zgesv failed with info = " << info << exit(FatalError);
            }

            for (label celli = 0; celli < nCells; ++celli)
            {
                psi[celli] = b[celli];
            }

            Info<< "dense complex solve: " << nCells << " cells" << endl;
        }
        else
        {
            // matrix-free complex BiCGStab, diagonal preconditioner
            std::vector<cplx> diagInv(nCells, cplx(1, 0));
            {
                std::vector<cplx> e(nCells, cplx(0, 0));
                std::vector<cplx> col(nCells, cplx(0, 0));

                for (label celli = 0; celli < nCells; ++celli)
                {
                    e[celli] = 1.0;
                    applyM(e, col);
                    diagInv[celli] = 1.0/col[celli];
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
                omg = (std::abs(tt) > VSMALL) ? dot(t, s)/tt : cplx(1, 0);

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
    }
    else
    {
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

        for (label celli = 0; celli < nCells; ++celli)
        {
            psi[celli] = cplx(psiaRe[celli], 0.0);
        }
    }

    volScalarField psiaReOut
    (
        IOobject("psiaRe", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar("psiaRe", dimensionSet(0, 2, -1, 0, 0, 0, 0), Zero)
    );
    volScalarField psiaImOut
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
        psiaReOut[celli] = psi[celli].real();
        psiaImOut[celli] = psi[celli].imag();
        paMag[celli] = rho0*omega*std::abs(psi[celli]);
    }

    Info<< "paMag max = " << gMax(paMag.primitiveField()) << endl;

    ++runTime;
    runTime.write();
    return 0;
}
