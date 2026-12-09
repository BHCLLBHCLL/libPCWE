/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 libPCWE contributors.
-------------------------------------------------------------------------------
License
    This file is part of libPCWE.

    libPCWE is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "pcweSolver.H"

#include "fvCFD.H"
#include "fvmD2dt2.H"

#include <fstream>
#include <sstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * //

volScalarField pcweSolver::readRho
(
    fvMesh& mesh,
    const Time& runTime,
    const dimensionedScalar& rho0
)
{
    IOobject rhoHeader
    (
        "rho", runTime.timeName(), mesh,
        IOobject::MUST_READ, IOobject::NO_WRITE, false
    );

    if (rhoHeader.typeHeaderOk<volScalarField>(true))
    {
        const volScalarField rhoF(rhoHeader, mesh);

        Info<< "Generalised PCWE: rho in [" << gMin(rhoF) << ", "
            << gMax(rhoF) << "] kg/m3" << endl;

        return rhoF;
    }

    return volScalarField
    (
        IOobject
        (
            "rho", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        rho0
    );
}


volScalarField pcweSolver::readCSqr
(
    fvMesh& mesh,
    const Time& runTime,
    const dimensionedScalar& c0
)
{
    const dimensionedScalar c0sq
    (
        "c0sq",
        sqr(c0.dimensions()),
        sqr(c0.value())
    );

    auto makeField = [&]()
    {
        return volScalarField
        (
            IOobject
            (
                "cSqr", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh,
            c0sq
        );
    };

    IOobject cHeader
    (
        "c",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );

    if (cHeader.typeHeaderOk<volScalarField>(true))
    {
        const volScalarField c(cHeader, mesh);

        Info<< "Variable sound speed: c in [" << gMin(c) << ", "
            << gMax(c) << "] m/s" << endl;

        volScalarField cSqr(makeField());
        cSqr == sqr(c);

        return cSqr;
    }

    return makeField();
}


autoPtr<volVectorField> pcweSolver::readUbar
(
    fvMesh& mesh,
    const Time& runTime,
    const dictionary& props
)
{
    // Manufactured 2D solution: build U = (a*y, b*x, 0) analytically so the
    // verification does not depend on a hand-written boundary field.
    if
    (
        props.subOrEmptyDict("source").getOrDefault<word>("type", "none")
     == "manufactured2D"
    )
    {
        const dictionary& src(props.subOrEmptyDict("source"));
        const scalar a(src.get<scalar>("a"));
        const scalar b(src.get<scalar>("b"));

        autoPtr<volVectorField> ptr
        (
            new volVectorField
            (
                IOobject
                (
                    "Ubar",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedVector("Ubar", dimVelocity, Zero)
            )
        );

        vectorField& U = ptr().primitiveFieldRef();
        const vectorField& C = mesh.C();

        forAll(U, celli)
        {
            U[celli] = vector(a*C[celli].y(), b*C[celli].x(), 0);
        }

        forAll(ptr().boundaryField(), patchi)
        {
            fvPatchVectorField& pf = ptr().boundaryFieldRef()[patchi];

            if (pf.type() == "empty")
            {
                continue;
            }

            const vectorField& Cf = pf.patch().Cf();

            forAll(pf, i)
            {
                pf[i] = vector(a*Cf[i].y(), b*Cf[i].x(), 0);
            }
        }

        Info<< "MMS: analytic mean flow U = (" << a << "*y, "
            << b << "*x, 0)" << endl;

        return ptr;
    }

    IOobject UbarHeader
    (
        "Ubar",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );

    if (UbarHeader.typeHeaderOk<volVectorField>(true))
    {
        autoPtr<volVectorField> ptr(new volVectorField(UbarHeader, mesh));

        Info<< "Convective correction: reading mean velocity Ubar"
            << " (max |Ubar| = " << gMax(mag(ptr().primitiveField()))
            << " m/s)" << endl;

        return ptr;
    }

    Info<< "Convective correction: no Ubar field -> static medium" << endl;

    return autoPtr<volVectorField>();
}


void pcweSolver::initialisePML()
{
    const dictionary& pmlDict = pcweProperties.subOrEmptyDict("pml");
    usePML = pmlDict.getOrDefault<bool>("active", false);

    if (usePML && variableDensity)
    {
        FatalErrorInFunction
            << "The split-field PML is not implemented for the generalised"
            << " (variable-density) PCWE; use impedance boundaries instead."
            << exit(FatalError);
    }

    if (!usePML)
    {
        return;
    }

    const scalar pmlL(pmlDict.get<scalar>("thickness"));
    const word pmlProfile(pmlDict.getOrDefault<word>("profile", "quadratic"));
    const word pmlSide(pmlDict.getOrDefault<word>("side", "both"));

    const label nExp
    (
        pmlProfile == "linear" ? 1 : (pmlProfile == "cubic" ? 3 : 2)
    );

    scalar pmlSmax(pmlDict.getOrDefault<scalar>("sigmaMax", -1));

    if (pmlSmax <= 0)
    {
        const scalar pmlR0(pmlDict.getOrDefault<scalar>("reflection", -1));

        if (pmlR0 <= 0)
        {
            FatalErrorInFunction
                << "pml: either sigmaMax or reflection (target coefficient)"
                << " must be given" << exit(FatalError);
        }

        // Standard polynomial-profile estimate:
        //   R = exp( -(m+1) c sigmaMax / (2 L) )
        pmlSmax =
           -(nExp + 1)*Foam::sqrt(gMax(cSqr))*Foam::log(pmlR0)/(2.0*pmlL);

        Info<< "PML: sigmaMax = " << pmlSmax
            << " 1/s from target reflection " << pmlR0 << endl;
    }

    Info<< "PML: thickness " << pmlL << " m, sigmaMax " << pmlSmax
        << " 1/s, profile " << pmlProfile << ", side " << pmlSide << endl;

    auto makeComponent = [&](const word& name)
    {
        return autoPtr<volScalarField>::New
        (
            IOobject
            (
                name, runTime.timeName(), mesh,
                IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE, true
            ),
            mesh,
            dimensionedScalar(name, dimArea/dimTime, Zero)
        );
    };

    psiaXPsl = makeComponent("psiaX");
    psiaYPsl = makeComponent("psiaY");
    psiaZPsl = makeComponent("psiaZ");
    psiaXOldPsl = makeComponent("psiaXOld");
    psiaYOldPsl = makeComponent("psiaYOld");
    psiaZOldPsl = makeComponent("psiaZOld");

    auto makeSigma = [&](const word& name, const direction cmpt)
    {
        autoPtr<volScalarField> sPtr
        (
            new volScalarField
            (
                IOobject
                (
                    name, runTime.timeName(), mesh,
                    IOobject::NO_READ, IOobject::NO_WRITE, false
                ),
                mesh,
                dimensionedScalar(name, dimless/dimTime, Zero)
            )
        );

        const boundBox& bb = mesh.bounds();
        const scalar lo(bb.min()[cmpt]);
        const scalar hi(bb.max()[cmpt]);

        const bool twoSided(pmlSide == "both");
        const scalar minWidth(twoSided ? 2.0*pmlL : pmlL);

        if ((hi - lo) > minWidth)
        {
            const vectorField& Cc = mesh.C();
            scalarField& s = sPtr().primitiveFieldRef();

            forAll(Cc, i)
            {
                scalar d = 0;

                if (pmlSide == "low")
                {
                    d = Cc[i][cmpt] - lo;
                }
                else if (pmlSide == "high")
                {
                    d = hi - Cc[i][cmpt];
                }
                else
                {
                    d = min(Cc[i][cmpt] - lo, hi - Cc[i][cmpt]);
                }

                if (d < pmlL)
                {
                    s[i] = pmlSmax*Foam::pow((pmlL - d)/pmlL, nExp);
                }
            }
        }

        return sPtr;
    };

    sigmaXPsl = makeSigma("sigmaX", vector::X);
    sigmaYPsl = makeSigma("sigmaY", vector::Y);
    sigmaZPsl = makeSigma("sigmaZ", vector::Z);

    label nLayerCells = 0;
    for (const scalar s : sigmaXPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }
    for (const scalar s : sigmaYPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }
    for (const scalar s : sigmaZPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }

    Info<< "PML: max sigma = (" << gMax(sigmaXPsl()) << ", "
        << gMax(sigmaYPsl()) << ", " << gMax(sigmaZPsl()) << ") 1/s,"
        << " layer cells = " << nLayerCells << endl;

    auto makeDiag = [&](const word& name, const direction cmpt)
    {
        tensor T(Zero);
        T(cmpt, cmpt) = 1;

        return autoPtr<volTensorField>::New
        (
            IOobject
            (
                name, runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE, false
            ),
            mesh,
            dimensionedTensor(name, dimless, T)
        );
    };

    diagXPsl = makeDiag("diagX", vector::X);
    diagYPsl = makeDiag("diagY", vector::Y);
    diagZPsl = makeDiag("diagZ", vector::Z);

    IOobject xStateHdr
    (
        "psiaX", runTime.timeName(), mesh,
        IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
    );
    const bool pmlRestart(xStateHdr.typeHeaderOk<volScalarField>(true));

    if (pmlRestart)
    {
        Info<< "PML: restart, layer state read from " << runTime.timeName()
            << endl;

        psia == psiaXPsl() + psiaYPsl() + psiaZPsl();
    }
    else
    {
        const dimensionedScalar zeroPsi("zeroPsi", psia.dimensions(), Zero);
        psiaXPsl() == psia;
        psiaYPsl() == zeroPsi;
        psiaZPsl() == zeroPsi;
        psiaXOldPsl() == psiaXPsl();
        psiaYOldPsl() == psiaYPsl();
        psiaZOldPsl() == psiaZPsl();
    }
}


void pcweSolver::initialise()
{
    const dictionary& initDict
    (
        pcweProperties.subOrEmptyDict("initialisation")
    );
    const word initType(initDict.getOrDefault<word>("type", "none"));

    if (initType == "uniform")
    {
        psia == dimensionedScalar
        (
            "init",
            psia.dimensions(),
            initDict.get<scalar>("value")
        );
    }
    else if (initType == "gaussianPulse")
    {
        const vector x0(initDict.get<vector>("origin"));
        const scalar sigma(initDict.get<scalar>("sigma"));
        const scalar amp(initDict.getOrDefault<scalar>("amplitude", 1));

        Info<< "Initialising Gaussian pulse: origin = " << x0
            << ", sigma = " << sigma << ", amplitude = " << amp << endl;

        const vectorField& Cc = mesh.C().field();
        scalarField& psi = psia.primitiveFieldRef();

        forAll(Cc, celli)
        {
            const scalar r2(magSqr(Cc[celli] - x0));
            psi[celli] = amp*Foam::exp(-0.5*r2/(sigma*sigma));
        }

        psia.correctBoundaryConditions();
    }
    else if (initType != "none")
    {
        FatalIOErrorInFunction(initDict)
            << "Unknown initialisation type " << initType
            << ". Valid entries: none, uniform, gaussianPulse"
            << exit(FatalIOError);
    }

    psia.oldTime() == psia;

    // On a restart the previous time level is available as <field>_0
    // (written by OpenFOAM next to the field).  Without it the leapfrog
    // restarts with zero velocity and the run shows a start-up transient.
    {
        IOobject oldHdr
        (
            psia.name() + "_0",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false
        );

        if (oldHdr.typeHeaderOk<volScalarField>(true))
        {
            const volScalarField psim1(oldHdr, mesh);
            psia.oldTime().oldTime() == psim1;

            Info<< "Restart: previous time level read from "
                << oldHdr.name() << endl;
        }
        else
        {
            psia.oldTime().oldTime() == psia;
        }
    }

    psiOld2 == psia;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

pcweSolver::pcweSolver(fvMesh& mesh, const Time& runTime)
:
    mesh(mesh),
    runTime(runTime),
    pcweProperties
    (
        IOobject
        (
            "pcweProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    c0("c0", dimVelocity, pcweProperties),
    rho0("rho0", dimDensity, pcweProperties),
    cSqr(readCSqr(mesh, runTime, c0)),
    rho(readRho(mesh, runTime, rho0)),
    variableDensity
    (
        IOobject
        (
            "rho", runTime.timeName(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE, false
        ).typeHeaderOk<volScalarField>(true)
    ),
    maxAcousticCo(pcweProperties.getOrDefault<scalar>("maxAcousticCo", 0.4)),
    fMax(pcweProperties.getOrDefault<scalar>("fMax", -1)),
    waveSpeed(Foam::sqrt(gMax(cSqr))),
    dxMin(gMin(Foam::pow(mesh.V().field(), 1.0/3.0))),
    dxMax(gMax(Foam::pow(mesh.V().field(), 1.0/3.0))),
    psia
    (
        IOobject
        (
            "psia",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    pa
    (
        IOobject
        (
            "pa",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("pa", dimPressure, Zero)
    ),
    psiOld2
    (
        IOobject
        (
            "psiOld2",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        psia
    ),
    source
    (
        IOobject
        (
            "sourceTerm",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            pcweProperties.subOrEmptyDict("source").getOrDefault<bool>
            (
                "writeSource",
                false
            )
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("sourceTerm", dimArea/pow3(dimTime), Zero)
    ),
    theta
    (
        IOobject
        (
            "theta",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar("theta", dimArea/sqr(dimTime), Zero)
    ),
    monitorInterval(max(pcweProperties.getOrDefault<label>("monitorInterval", 1), 1)),
    fvOptions_(fv::options::New(mesh)),
    sourceType(pcweProperties.subOrEmptyDict("source").getOrDefault<word>("type", "none")),
    sourceAmplitude(pcweProperties.subOrEmptyDict("source").getOrDefault<scalar>("amplitude", 0)),
    sourceFrequency(pcweProperties.subOrEmptyDict("source").getOrDefault<scalar>("frequency", 0)),
    sourceOrigin(pcweProperties.subOrEmptyDict("source").getOrDefault<vector>("origin", vector::zero)),
    sourceSigma(pcweProperties.subOrEmptyDict("source").getOrDefault<scalar>("sigma", 0)),
    sourceDuration(pcweProperties.subOrEmptyDict("source").getOrDefault<scalar>("duration", 1e12)),
    sourceRamp(pcweProperties.subOrEmptyDict("source").getOrDefault<scalar>("rampTime", -1)),
    sourceSeparation
    (
        pcweProperties.subOrEmptyDict("source").getOrDefault<vector>
        (
            "separation",
            vector(0.01, 0, 0)
        )
    ),
    sourceSeparation2
    (
        pcweProperties.subOrEmptyDict("source").getOrDefault<vector>
        (
            "separation2",
            vector(0, 0.01, 0)
        )
    ),
    sourceWrite
    (
        pcweProperties.subOrEmptyDict("source").getOrDefault<bool>
        (
            "writeSource",
            false
        )
    ),
    sourceFilterPasses
    (
        pcweProperties.subOrEmptyDict("source").getOrDefault<label>
        (
            "filterPasses",
            0
        )
    ),
    UbarPtr(readUbar(mesh, runTime, pcweProperties)),
    UbarZero
    (
        IOobject
        (
            "UbarZero", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedVector("UbarZero", dimVelocity, Zero)
    ),
    Ubar(UbarPtr.valid() ? UbarPtr() : UbarZero),
    phiConv
    (
        IOobject
        (
            "phiConv", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        fvc::interpolate(Ubar) & mesh.Sf()
    ),
    convectionScheme
    (
        pcweProperties.getOrDefault<word>("convectionScheme", "skew")
    ),
    flowFormulation
    (
        pcweProperties.getOrDefault<word>("flowFormulation", "standard")
    ),
    convCorrection
    (
        IOobject
        (
            "convCorrection", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar("convCorrection", dimArea/pow3(dimTime), Zero)
    ),
    verifyActive(false),
    verifyInterval(1),
    mmsAmplitude(0),
    mmsKx(0),
    mmsKy(0),
    mmsOmega(0),
    mmsU0(0),
    mmsU1(0),
    mmsA(0),
    mmsB(0),
    usePML(false),
    pmlFormulation
    (
        pcweProperties.subOrEmptyDict("pml").getOrDefault<word>
        (
            "formulation",
            "splitField"
        )
    )
{
    // Input validation
    if (c0.value() <= 0)
    {
        FatalErrorInFunction
            << "c0 must be positive, got " << c0.value()
            << exit(FatalError);
    }

    if (rho0.value() <= 0)
    {
        FatalErrorInFunction
            << "rho0 must be positive, got " << rho0.value()
            << exit(FatalError);
    }

    if (maxAcousticCo <= 0 || maxAcousticCo > 1)
    {
        FatalErrorInFunction
            << "maxAcousticCo must be in (0, 1], got " << maxAcousticCo
            << exit(FatalError);
    }

    // Manufactured-solution verification (MMS) configuration. The source and
    // the exact solution share the parameters, so the test cannot drift.
    if (sourceType == "manufactured1D")
    {
        const dictionary& mmsDict(pcweProperties.subOrEmptyDict("source"));

        mmsAmplitude = mmsDict.get<scalar>("amplitude");
        mmsKx = mmsDict.get<scalar>("kx");
        mmsOmega = mmsDict.get<scalar>("omega");
        mmsU0 = mmsDict.getOrDefault<scalar>("u0", 0);
        mmsU1 = mmsDict.getOrDefault<scalar>("u1", 0);

        Info<< "MMS source: A=" << mmsAmplitude << " kx=" << mmsKx
            << " omega=" << mmsOmega
            << " U=(" << mmsU0 << " + " << mmsU1 << "*x, 0, 0)"
            << "  flowFormulation=" << flowFormulation << endl;
    }
    else if (sourceType == "manufactured2D")
    {
        const dictionary& mmsDict(pcweProperties.subOrEmptyDict("source"));

        mmsAmplitude = mmsDict.get<scalar>("amplitude");
        mmsKx = mmsDict.get<scalar>("kx");
        mmsKy = mmsDict.get<scalar>("ky");
        mmsOmega = mmsDict.get<scalar>("omega");
        mmsA = mmsDict.get<scalar>("a");
        mmsB = mmsDict.get<scalar>("b");

        Info<< "MMS source (2D): A=" << mmsAmplitude << " k=(" << mmsKx
            << "," << mmsKy << ") omega=" << mmsOmega
            << " U=(" << mmsA << "*y, " << mmsB << "*x, 0)"
            << "  flowFormulation=" << flowFormulation << endl;
    }

    const dictionary& verifyDict
    (
        pcweProperties.subOrEmptyDict("verification")
    );

    verifyActive = verifyDict.getOrDefault<bool>("active", false);
    verifyInterval = max(verifyDict.getOrDefault<label>("interval", 1), 1);

    if
    (
        verifyActive
     && sourceType != "manufactured1D"
     && sourceType != "manufactured2D"
    )
    {
        FatalIOErrorInFunction(verifyDict)
            << "verification is only available with"
            << " source::type manufactured1D or manufactured2D"
            << exit(FatalIOError);
    }

    Info<< "Cell size range: [" << dxMin << ", " << dxMax << "] m"
        << "  -> dx_min/c0 = " << dxMin/c0.value() << " s" << endl;

    if (!fvOptions_.optionList::size())
    {
        Info<< "No finite volume options present" << endl;
    }

    // Mapped source snapshots (type "field"): see pcweTimeInterpolation
    if (sourceType == "field")
    {
        const dictionary& sourceDict
        (
            pcweProperties.subOrEmptyDict("source")
        );

        const bool sourceTimeDirs
        (
            sourceDict.getOrDefault<bool>("timeDirs", false)
        );
        const fileName sourceDir
        (
            sourceDict.getOrDefault<fileName>
            (
                "sourceDir",
                "constant/sourceData"
            )
        );
        const word sourceOrder
        (
            sourceDict.getOrDefault<word>("interpolation", "cubic")
        );
        const word sourceOutOfRange
        (
            sourceDict.getOrDefault<word>("outOfRange", "error")
        );

        sourceInterp.reset
        (
            new pcweTimeInterpolation
            (
                mesh,
                sourceDir,
                "pcweSource",
                sourceOrder,
                sourceTimeDirs,
                sourceOutOfRange
            )
        );

        if (sourceOutOfRange == "error")
        {
            const scalar tEnd(runTime.endTime().value());
            const scalar tSrcLast(sourceInterp->tLast());
            const scalar tol(0.5*runTime.deltaTValue());

            if (tEnd > tSrcLast + tol)
            {
                FatalErrorInFunction
                    << "endTime = " << tEnd
                    << " s exceeds the last source snapshot at " << tSrcLast
                    << " s." << nl
                    << "Available source window: [" << sourceInterp->tFirst()
                    << ", " << tSrcLast << "] s." << nl
                    << "Shorten endTime, map more snapshots, or set" << nl
                    << "    outOfRange  hold;   // or zero" << nl
                    << "in pcweProperties::source to accept a clamped source."
                    << exit(FatalError);
            }
        }
    }

    initialise();
    initialisePML();
}


// * * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * //

pcweSolver::~pcweSolver()
{}


// * * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

void pcweSolver::updateSource()
{
    if (sourceType == "field")
    {
        source == sourceInterp->value(runTime.timeOutputValue());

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
    else if (sourceType == "dipole" || sourceType == "quadrupole")
    {
        const vectorField& Cc = mesh.C().field();
        scalarField& s = source.primitiveFieldRef();

        const scalar t = runTime.value();
        const scalar omega = 2.0*constant::mathematical::pi*sourceFrequency;

        scalar rampTime = sourceRamp;
        if (rampTime < 0)
        {
            rampTime = (sourceFrequency > 0) ? 2.0/sourceFrequency : 0;
        }
        const scalar ramp = (t < rampTime) ? sqr(t/rampTime) : 1.0;

        const scalar signal = sourceAmplitude*ramp*Foam::sin(omega*t);

        const vector d1(0.5*sourceSeparation);
        const vector d2(0.5*sourceSeparation2);
        const scalar sig2 = sqr(sourceSigma);

        auto gaussian = [&](const vector& x, const vector& x0)
        {
            return Foam::exp(-0.5*magSqr(x - x0)/sig2);
        };

        forAll(Cc, celli)
        {
            const vector& x = Cc[celli];

            scalar shape = 0;

            if (sourceType == "dipole")
            {
                shape =
                    gaussian(x, sourceOrigin + d1)
                  - gaussian(x, sourceOrigin - d1);
            }
            else
            {
                shape =
                    gaussian(x, sourceOrigin + d1 + d2)
                  - gaussian(x, sourceOrigin + d1 - d2)
                  - gaussian(x, sourceOrigin - d1 + d2)
                  + gaussian(x, sourceOrigin - d1 - d2);
            }

            s[celli] = signal*shape;
        }

        if (runTime.timeIndex() <= 1)
        {
            const scalarField& V = mesh.V().field();
            scalar sourceIntegral = 0;
            forAll(s, celli)
            {
                sourceIntegral += V[celli]*s[celli];
            }
            reduce(sourceIntegral, sumOp<scalar>());

            Info<< "pcweSolver: " << sourceType
                << " source, volume integral = " << sourceIntegral << nl;
        }

        source.correctBoundaryConditions();
    }
    else if (sourceType == "lighthill")
    {
        if (!lighthillT.valid())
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
        }

        // Pressure-equation source: q = d^2 T_ij / dx_i dx_j  [Pa/m^2]
        const volScalarField q(fvc::div(fvc::div(lighthillT())));

        // Source potential S satisfying the auxiliary transport equation
        //   dS/dt + U.grad(S) = q/rho0
        // (reduces to the time integral for U = 0).  The field is read from
        // 0/S when present so that the user controls the inlet/outlet BCs.
        if (!lighthillS.valid())
        {
            IOobject sHdr
            (
                "S", runTime.timeName(), mesh,
                IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
            );

            if (sHdr.typeHeaderOk<volScalarField>(true))
            {
                lighthillS.reset(new volScalarField(sHdr, mesh));
            }
            else
            {
                lighthillS.reset
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            "S", runTime.timeName(), mesh,
                            IOobject::NO_READ, IOobject::NO_WRITE, false
                        ),
                        mesh,
                        dimensionSet(0, 0, -1, 0, 0, 0, 0),
                        "zeroGradient"
                    )
                );
            }
        }

        const surfaceScalarField phiU
        (
            "phiU", fvc::interpolate(Ubar) & mesh.Sf()
        );

        fvScalarMatrix Seq
        (
            fvm::ddt(lighthillS()) + fvm::div(phiU, lighthillS())
           == q/rho0
        );
        Seq.solve();

        // The solver's RHS is c0^2 S_psi with S_psi = S.
        source = sqr(c0)*lighthillS();

        source.correctBoundaryConditions();
    }
    else if (sourceType == "manufactured1D")
    {
        const vectorField& Cc = mesh.C().field();
        scalarField& s = source.primitiveFieldRef();

        const scalar t = runTime.value();
        const scalar ct = Foam::cos(mmsOmega*t);
        const scalar st = Foam::sin(mmsOmega*t);
        const scalar c0Sqr = sqr(c0.value());

        forAll(Cc, celli)
        {
            const scalar x = Cc[celli].x();

            const scalar sx = Foam::sin(mmsKx*x);
            const scalar cx = Foam::cos(mmsKx*x);

            // Mean flow U = (u0 + u1*x, 0, 0): dU/dx = u1, div(U) = u1
            const scalar U = mmsU0 + mmsU1*x;

            const scalar psiX  = mmsAmplitude*mmsKx*cx*ct;
            const scalar psiXX = -mmsAmplitude*mmsKx*mmsKx*sx*ct;
            const scalar psiT  = -mmsAmplitude*mmsOmega*sx*st;
            const scalar psiTT = -mmsAmplitude*mmsOmega*mmsOmega*sx*ct;
            const scalar psiXT = -mmsAmplitude*mmsKx*mmsOmega*cx*st;

            const scalar g  = U*psiX;
            const scalar gX = mmsU1*psiX + U*psiXX;

            scalar conv =
                2.0*U*psiXT
              + (U*mmsU1)*psiX
              + U*gX;

            if (flowFormulation == "withDivergence")
            {
                conv += mmsU1*(psiT + g);
            }

            // The solver assembles  psi_tt - c0^2 laplacian(psi) = S - conv
            // (fvMatrix::operator+= subtracts from the source), which is the
            // physical PCWE  D2psi/Dt2 - c0^2 laplacian(psi) = S.  Hence the
            // manufactured source is S = psi_tt - c0^2 psi_xx + conv.
            s[celli] = psiTT - c0Sqr*psiXX + conv;
        }

        source.correctBoundaryConditions();
    }
    else if (sourceType == "manufactured2D")
    {
        const vectorField& Cc = mesh.C().field();
        scalarField& s = source.primitiveFieldRef();

        const scalar t = runTime.value();
        const scalar ct = Foam::cos(mmsOmega*t);
        const scalar st = Foam::sin(mmsOmega*t);
        const scalar c0Sqr = sqr(c0.value());

        forAll(Cc, celli)
        {
            const scalar x = Cc[celli].x();
            const scalar y = Cc[celli].y();

            const scalar sx = Foam::sin(mmsKx*x);
            const scalar cx = Foam::cos(mmsKx*x);
            const scalar sy = Foam::sin(mmsKy*y);
            const scalar cy = Foam::cos(mmsKy*y);

            // U = (a*y, b*x, 0): non-symmetric grad(U), div(U) = 0
            const scalar Ux = mmsA*y;
            const scalar Uy = mmsB*x;

            const scalar psiX  = mmsAmplitude*mmsKx*cx*sy*ct;
            const scalar psiY  = mmsAmplitude*mmsKy*sx*cy*ct;
            const scalar psiXX = -mmsAmplitude*mmsKx*mmsKx*sx*sy*ct;
            const scalar psiYY = -mmsAmplitude*mmsKy*mmsKy*sx*sy*ct;
            const scalar psiXY = mmsAmplitude*mmsKx*mmsKy*cx*cy*ct;
            const scalar psiTT = -mmsAmplitude*mmsOmega*mmsOmega*sx*sy*ct;
            const scalar psiXT = -mmsAmplitude*mmsKx*mmsOmega*cx*sy*st;
            const scalar psiYT = -mmsAmplitude*mmsKy*mmsOmega*sx*cy*st;

            const scalar gX = mmsA*y*psiXX + mmsB*psiY + mmsB*x*psiXY;
            const scalar gY = mmsA*psiX + mmsA*y*psiXY + mmsB*x*psiYY;

            const scalar conv =
                2.0*(Ux*psiXT + Uy*psiYT)
              + (mmsA*mmsB*x*psiX + mmsA*mmsB*y*psiY)
              + (Ux*gX + Uy*gY);

            s[celli] = psiTT - c0Sqr*(psiXX + psiYY) + conv;
        }

        source.correctBoundaryConditions();
    }

    applySourceFilter();
}


tmp<volScalarField> pcweSolver::laplacianHarmonic
(
    const volScalarField& gamma,
    const volScalarField& psi
) const
{
    surfaceScalarField gammaf
    (
        IOobject
        (
            "gammaf", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar("gammaf", gamma.dimensions(), Zero)
    );

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& g = gamma.primitiveField();

    forAll(nei, facei)
    {
        const scalar gP = g[own[facei]];
        const scalar gN = g[nei[facei]];
        gammaf[facei] = 2.0*gP*gN/max(gP + gN, VSMALL);
    }

    forAll(gammaf.boundaryField(), patchi)
    {
        const fvPatchScalarField& gp = gamma.boundaryField()[patchi];
        fvsPatchScalarField& gfp = gammaf.boundaryFieldRef()[patchi];

        forAll(gp, i)
        {
            gfp[i] = gp[i];
        }
    }

    return fvc::div(gammaf*fvc::snGrad(psi)*mesh.magSf());
}


void pcweSolver::setLighthillT(const volSymmTensorField& T)
{
    lighthillT.reset(new volSymmTensorField(T));
}


void pcweSolver::setSource(const volScalarField& S)
{
    source == S;
    source.correctBoundaryConditions();

    applySourceFilter();
}


void pcweSolver::applySourceFilter()
{
    if (sourceFilterPasses <= 0)
    {
        return;
    }

    volScalarField alpha
    (
        IOobject
        (
            "sourceFilterAlpha", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedScalar("alpha", dimArea, Zero)
    );

    const scalarField& V = mesh.V();
    scalarField& a = alpha.primitiveFieldRef();

    forAll(a, celli)
    {
        a[celli] = 0.05*sqr(Foam::cbrt(V[celli]));
    }

    for (label pass = 0; pass < sourceFilterPasses; ++pass)
    {
        // Filter a copy whose boundary values equal the adjacent cell
        // values, so the boundary faces carry no flux and the smoothing is
        // integral-preserving regardless of the field's actual BC type.
        volScalarField Sf(source);

        forAll(Sf.boundaryField(), patchi)
        {
            fvPatchScalarField& pf = Sf.boundaryFieldRef()[patchi];

            if (pf.type() != "empty")
            {
                pf == pf.patchInternalField();
            }
        }

        source += alpha*fvc::laplacian(Sf);
    }

    source.correctBoundaryConditions();

    if (runTime.timeIndex() <= 1)
    {
        Info<< "pcweSolver: source filtered with " << sourceFilterPasses
            << " Laplacian passes" << endl;
    }
}




void pcweSolver::advance()
{
    if (runTime.timeIndex() == 1)
    {
        volScalarField& psi0 = psia.oldTime();
        volScalarField& psim1 = psia.oldTime().oldTime();

        // Consistent start for zero initial velocity:
        //   psi^{-1} = psi^0 + 0.5 dt^2 psi_tt^0,
        //   psi_tt^0 = c0^2 laplacian(psi^0) + S^0 (+ convection)
        // Omitting the source here leaves a 0.5*dt*S velocity error, which
        // makes the whole scheme first-order in time for source-driven runs.
        psim1 ==
            psi0
          + 0.5*sqr(runTime.deltaT())
           *(sqr(c0)*fvc::laplacian(psi0) + source);

        // The convective part of psi_tt^0, assuming zero initial velocity
        // (psi_t(0) = 0). Omitting it also leaves an O(dt) start-up error
        // when the mean flow is non-uniform.
        if (UbarPtr.valid())
        {
            const volScalarField gradPsi0
            (
                "gradPsi0",
                Ubar & fvc::grad(psi0)
            );
            const volTensorField gradU0("gradU0", fvc::grad(Ubar));
            const volVectorField UgradU0("UgradU0", Ubar & gradU0);

            volScalarField conv0
            (
                "conv0",
                (UgradU0 & fvc::grad(psi0))
              + (Ubar & fvc::grad(gradPsi0))
            );

            if (flowFormulation == "withDivergence")
            {
                conv0 += fvc::div(Ubar)*gradPsi0;
            }

            // psi_tt = c0^2 laplacian(psi) + S - conv  (the assembler
            // subtracts conv from the source), hence the minus sign.
            psim1 -= 0.5*sqr(runTime.deltaT())*conv0;
        }
    }

    if (usePML)
    {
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
        const dimensionedScalar dt2S
        (
            "dt2", sqr(dimTime), sqr(runTime.deltaTValue())
        );

        const volScalarField lapX(fvc::laplacian(diagXPsl(), psia));
        const volScalarField lapY(fvc::laplacian(diagYPsl(), psia));
        const volScalarField lapZ(fvc::laplacian(diagZPsl(), psia));

        volScalarField Xnew
        (
            "psiaXNew",
            2.0*X - Xold
          + dt2S*cSqr*lapX
          + dt2S*source
        );

        volScalarField Ynew
        (
            "psiaYNew",
            2.0*Y - Yold
          + dt2S*cSqr*lapY
        );

        volScalarField Znew
        (
            "psiaZNew",
            2.0*Z - Zold
          + dt2S*cSqr*lapZ
        );

        if (pmlFormulation == "splitField")
        {
            // Classical split-field PML (Berenger):
            //   d2psi_x/dt2 + 2 sigma_x dpsi_x/dt + sigma_x^2 psi_x
            //       = c0^2 d2psi/dx2
            // The legacy formulation dropped the factor 2 and the sigma^2
            // term, which makes the layer a damping sponge that reflects
            // when it is thin.
            Xnew -= 2.0*sigmaX*dtS*(X - Xold) + dt2S*sqr(sigmaX)*X;
            Ynew -= 2.0*sigmaY*dtS*(Y - Yold) + dt2S*sqr(sigmaY)*Y;
            Znew -= 2.0*sigmaZ*dtS*(Z - Zold) + dt2S*sqr(sigmaZ)*Z;
        }
        else
        {
            Xnew -= sigmaX*dtS*(X - Xold);
            Ynew -= sigmaY*dtS*(Y - Yold);
            Znew -= sigmaZ*dtS*(Z - Zold);
        }

        Xold == X;
        Yold == Y;
        Zold == Z;

        X == Xnew;
        Y == Ynew;
        Z == Znew;

        psia == X + Y + Z;
        psia.correctBoundaryConditions();
    }
    else
    {
        tmp<volScalarField> tLap;

    if (variableDensity)
    {
        // Generalised PCWE (conservation form):
        //   psi_tt = rho c^2 div( (1/rho) grad(psi) )
        // with u = -(1/rho) grad(psi) and p = psi_t.
        const volScalarField rhoC2(rho*cSqr);
        const volScalarField gamma(1.0/rho);

        tLap = rhoC2*laplacianHarmonic(gamma, psia);
    }
    else
    {
        tLap = cSqr*fvc::laplacian(psia);
    }

    fvScalarMatrix psiaEqn
    (
        fvm::d2dt2(psia) - tLap
       ==
        source + fvOptions_.d2dt2(psia)
    );

        if (UbarPtr.valid())
        {
            const volScalarField& psiN = psia.oldTime();
            const volScalarField& psiNm1 = psia.oldTime().oldTime();

            volScalarField dpsidt
            (
                "dpsidt",
                (psiN - psiNm1)/runTime.deltaT()
            );

            // BDF2 estimate of psi_t at the old time level: the leapfrog
            // evaluates the operator at t^n, so psi_t must be evaluated
            // there. BDF1 is only first order; BDF2 is used once t^{n-2}
            // is available (timeIndex >= 3).
            if (runTime.timeIndex() >= 3)
            {
                dpsidt =
                    (3.0*psiN - 4.0*psiNm1 + psiOld2)
                   /(2.0*runTime.deltaT());
            }

            const volScalarField gradPsi("gradPsi", Ubar & fvc::grad(psia));

            if (convectionScheme == "plain")
            {
                convCorrection =
                    2.0*(Ubar & fvc::grad(dpsidt))
                  + (Ubar & fvc::grad(gradPsi));
            }
            else
            {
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

            // Full PCWE: when the mean flow is not spatially uniform the
            // convective derivative also contributes (U.grad U).grad psi
            // (PCWE_DEV.md D1-1).  With "withDivergence" the div(U) terms of
            // the conservative form are added as well (cf. openCFS
            // flowFormulation="withDivergence").
            {
                const volTensorField gradU("gradU", fvc::grad(Ubar));
                const volVectorField UgradU("UgradU", Ubar & gradU);

                convCorrection += UgradU & fvc::grad(psia);

                if (flowFormulation == "withDivergence")
                {
                    const volScalarField divU("divU", fvc::div(Ubar));
                    convCorrection += divU*(dpsidt + gradPsi);
                }
            }


            psiaEqn += convCorrection;
        }

        psiaEqn.solve();

        // Roll the third time level: after this solve psia holds t^n,
        // psia.oldTime() holds t^{n-1} and psia.oldTime().oldTime() holds
        // t^{n-2} - exactly the third level needed by the next BDF2 step.
        if (UbarPtr.valid())
        {
            psiOld2 == psia.oldTime().oldTime();
        }
    }
}


void pcweSolver::computePa()
{
    if (runTime.timeIndex() >= 2)
    {
        pa =
            rho0
           *(
                1.5*psia
              - 2.0*psia.oldTime()
              + 0.5*psia.oldTime().oldTime()
            )/runTime.deltaT();
    }
    else
    {
        pa = rho0*fvc::ddt(psia);
    }

    pa.correctBoundaryConditions();
}


void pcweSolver::monitor()
{
    const scalar maxPsi = gMax(mag(psia.primitiveField()));

    if (!finite(maxPsi))
    {
        FatalErrorInFunction
            << "Non-finite psi detected: max|psia| = " << maxPsi
            << " at time " << runTime.timeName()
            << abort(FatalError);
    }

    const bool monitorNow
    (
        monitorInterval <= 1
     || (runTime.timeIndex() % monitorInterval) == 0
    );

    if (!monitorNow)
    {
        return;
    }

    if (runTime.timeIndex() >= 2)
    {
        theta == (psia - psia.oldTime().oldTime())/(2.0*runTime.deltaT());
    }
    else
    {
        theta == pa/rho0;
    }

    const scalar c0Sqr = sqr(c0.value());

    const scalar energy =
        gSum
        (
            mesh.V().field()
           *(
                0.5*sqr(theta.primitiveField())/c0Sqr
              + 0.5*magSqr(fvc::grad(psia)().primitiveField())
            )
        )/rho0.value();

    const scalar maxPa = gMax(mag(pa.primitiveField()));

    if (!finite(maxPa))
    {
        FatalErrorInFunction
            << "Non-finite pa detected: max|pa| = " << maxPa
            << " at time " << runTime.timeName()
            << abort(FatalError);
    }

    static scalar energy0 = -1;
    if (energy0 < 0)
    {
        energy0 = (energy > 0) ? energy : 1;
    }

    if (Pstream::master())
    {
        static autoPtr<OFstream> monitorFile;

        if (!monitorFile)
        {
            const fileName monitorPath
            (
                mesh.time().globalPath()/"postProcessing/pcweMonitor"
            );
            mkDir(monitorPath);

            const fileName monitorFilepath(monitorPath/"monitor.dat");
            const bool writeHeader(!isFile(monitorFilepath));

            monitorFile = autoPtr<OFstream>::New
            (
                monitorFilepath,
                IOstreamOption::ASCII,
                IOstreamOption::APPEND
            );

            if (writeHeader)
            {
                (*monitorFile)()
                    << "# time deltaT Co energy E/E0 maxPsi maxPa" << nl;
            }
        }

        (*monitorFile)()
            << runTime.timeName() << ' '
            << runTime.deltaTValue() << ' '
            << waveSpeed*runTime.deltaTValue()/dxMin << ' '
            << energy << ' '
            << energy/energy0 << ' '
            << maxPsi << ' '
            << maxPa << nl;
    }
}


void pcweSolver::writeVerification()
{
    if (!verifyActive || (runTime.timeIndex() % verifyInterval) != 0)
    {
        return;
    }

    const vectorField& Cc = mesh.C().field();
    const scalarField& psi = psia.primitiveField();
    const scalarField& V = mesh.V().field();

    const scalar t = runTime.value();
    const scalar ct = Foam::cos(mmsOmega*t);

    scalar err2 = 0;
    scalar maxErr = 0;
    scalar vol = 0;

    forAll(Cc, celli)
    {
        scalar exact = 0;

        if (sourceType == "manufactured2D")
        {
            exact =
                mmsAmplitude
               *Foam::sin(mmsKx*Cc[celli].x())
               *Foam::sin(mmsKy*Cc[celli].y())
               *ct;
        }
        else
        {
            exact = mmsAmplitude*Foam::sin(mmsKx*Cc[celli].x())*ct;
        }

        const scalar e = psi[celli] - exact;

        err2 += e*e*V[celli];
        vol += V[celli];
        maxErr = max(maxErr, mag(e));
    }

    reduce(err2, sumOp<scalar>());
    reduce(vol, sumOp<scalar>());
    reduce(maxErr, maxOp<scalar>());

    if (Pstream::master())
    {
        if (!verifyFile.valid())
        {
            const fileName dir
            (
                mesh.time().globalPath()/"postProcessing/verification"
            );
            mkDir(dir);
            verifyFile.reset(new OFstream(dir/"error.dat"));
            (*verifyFile)() << "# time L2 Linf" << nl;
        }

        (*verifyFile)()
            << runTime.timeName() << ' '
            << Foam::sqrt(err2/vol) << ' '
            << maxErr << nl;
    }
}


void pcweSolver::writeObservers()
{
    const dictionary& obsDict = pcweProperties.subOrEmptyDict("observers");

    if (obsDict.empty())
    {
        return;
    }

    const fileName dataDir
    (
        pcweProperties.getOrDefault<fileName>
        (
            "acousticDataDir",
            "../acousticData"
        )
    );

    fileName absDir = dataDir;
    absDir.expand();
    if (!absDir.isAbsolute())
    {
        absDir =
            mesh.time().rootPath()
           /mesh.time().globalCaseName()
           /absDir;
    }

    if (Pstream::master())
    {
        mkDir(absDir);
    }

    static PtrList<OFstream> streams;
    static scalarList lastWritten;

    if (Pstream::master() && !streams.size())
    {
        streams.setSize(obsDict.size());
        lastWritten.setSize(obsDict.size());
        forAll(lastWritten, i)
        {
            lastWritten[i] = -GREAT;
        }
    }

    label obsI = 0;

    for (const entry& e : obsDict)
    {
        if (!e.isDict())
        {
            ++obsI;
            continue;
        }

        const dictionary& od = e.dict();
        const word name = e.keyword();
        const point loc = od.get<point>("position");

        scalar pSamp = 0;
        label nFound = 0;

        const label celli = mesh.findCell(loc);
        if (celli >= 0)
        {
            pSamp = pa[celli];
            nFound = 1;
        }

        reduce(nFound, sumOp<label>());
        reduce(pSamp, sumOp<scalar>());

        if (nFound > 1)
        {
            pSamp /= nFound;
        }

        if (Pstream::master())
        {
            const fileName outFile(absDir/(name + "-time.dat"));

            if (!streams.set(obsI))
            {
                const bool writeHeader
                (
                    !isFile(outFile) || fileSize(outFile) == 0
                );

                streams.set
                (
                    obsI,
                    new OFstream
                    (
                        outFile,
                        IOstreamOption::ASCII,
                        IOstreamOption::APPEND
                    )
                );

                scalar tLast(-GREAT);

                if (!writeHeader)
                {
                    std::ifstream in(outFile.c_str());
                    std::string line;

                    while (std::getline(in, line))
                    {
                        if (line.empty() || line[0] == '#')
                        {
                            continue;
                        }

                        std::istringstream iss(line);
                        scalar t = 0;
                        if (iss >> t)
                        {
                            tLast = max(tLast, t);
                        }
                    }
                }

                lastWritten[obsI] = tLast;

                if (writeHeader)
                {
                    streams[obsI]
                        << "# PCWE (pcweFoam) observer pressure"
                        << " - libAcoustics format" << nl
                        << "# Time " << name << "_pFluct" << nl;
                }
            }

            const scalar tNow(runTime.timeOutputValue());

            if (tNow > lastWritten[obsI] + 0.25*runTime.deltaTValue())
            {
                streams[obsI]
                    << runTime.timeName() << ' ' << pSamp << nl;

                lastWritten[obsI] = tNow;

                streams[obsI].flush();
            }
        }

        ++obsI;
    }
}


scalar pcweSolver::courant() const
{
    return (dxMin > 0) ? waveSpeed*runTime.deltaTValue()/dxMin : 0;
}


scalar pcweSolver::maxDeltaT() const
{
    scalar dtMax = (dxMin > 0) ? maxAcousticCo*dxMin/waveSpeed : GREAT;

    if (fMax > 0)
    {
        dtMax = min(dtMax, 1.0/(20.0*fMax));
    }

    return dtMax;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
