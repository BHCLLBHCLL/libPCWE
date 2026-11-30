Info<< "\nReading pcweProperties" << endl;

IOdictionary pcweProperties
(
    IOobject
    (
        "pcweProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Ambient speed of sound [m/s]
const dimensionedScalar c0("c0", dimVelocity, pcweProperties);

// Ambient density [kg/m^3]
const dimensionedScalar rho0("rho0", dimDensity, pcweProperties);

// Maximum acoustic Courant number (optional, default 0.4)
const scalar maxAcousticCo
(
    pcweProperties.getOrDefault<scalar>("maxAcousticCo", 0.4)
);

// Highest frequency of interest [Hz] (optional; used to bound deltaT)
const scalar fMax(pcweProperties.getOrDefault<scalar>("fMax", -1));

// Wave speed for the Courant number; M1 (no mean flow): c0
const scalar waveSpeed(c0.value());

Info<< "\nReading field psia" << endl;

volScalarField psia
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
);

// Acoustic pressure [Pa]
volScalarField pa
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
);

// Volumetric source term S = -(1/rho0) Dp_ic/Dt  [m^2/s^3]
// Registry name is "sourceTerm" (NOT "source") so that timeDirs
// snapshots stored as <t>/source can be read without colliding with
// this working field.  NO_WRITE: never overwrite mapped snapshots.
volScalarField source
(
    IOobject
    (
        "sourceTerm",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("sourceTerm", dimArea/pow3(dimTime), Zero)
);

// Minimum/maximum cell size (for the acoustic Courant number) [m]
const scalar dxMin(gMin(Foam::pow(mesh.V().field(), 1.0/3.0)));
const scalar dxMax(gMax(Foam::pow(mesh.V().field(), 1.0/3.0)));
Info<< "Cell size range: [" << dxMin << ", " << dxMax << "] m"
    << "  -> dx_min/c0 = " << dxMin/c0.value() << " s" << endl;

// ---------------------------------------------------------------------
// Source configuration (pcweProperties::source)
// ---------------------------------------------------------------------
const dictionary& sourceDict = pcweProperties.subOrEmptyDict("source");
const word sourceType(sourceDict.getOrDefault<word>("type", "none"));

const scalar sourceAmplitude(sourceDict.getOrDefault<scalar>("amplitude", 0));
const scalar sourceFrequency(sourceDict.getOrDefault<scalar>("frequency", 0));
const vector sourceOrigin(sourceDict.getOrDefault<vector>("origin", vector::zero));
const scalar sourceSigma(sourceDict.getOrDefault<scalar>("sigma", 0));
const scalar sourceDuration(sourceDict.getOrDefault<scalar>("duration", 1e12));
const scalar sourceRamp(sourceDict.getOrDefault<scalar>("rampTime", -1));

// Mapped source snapshots (type "field"):
//   timeDirs true : snapshots are case time directories <case>/<t>/source
//                   (parallel-safe; distribute them with decomposePar)
//   timeDirs false: snapshots below sourceDir (serial)
autoPtr<pcweTimeInterpolation> sourceInterp;
if (sourceType == "field")
{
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

    // Behaviour past the last mapped snapshot (C2 review item)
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

    // The requested end time must lie inside the mapped source window
    // unless clamping was requested explicitly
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

// ---------------------------------------------------------------------
// Initialisation (pcweProperties::initialisation)
// Applied once at t = 0. Initial time derivative is zero.
// ---------------------------------------------------------------------
const dictionary& initDict = pcweProperties.subOrEmptyDict("initialisation");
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

// Store the initial old-time levels (zero initial time derivative).
// NOTE: at the first time step (timeIndex == 1) the pcweFoam loop
// applies a Taylor-corrected psi^(-1) so that the leapfrog start is
// second-order exact; see pcweFoam.C.
psia.oldTime() == psia;
psia.oldTime().oldTime() == psia;

// Runtime monitor interval: energy/extremes every N steps (the cheap
// NaN guard stays on every step). Set > 1 for production runs.
const label monitorInterval
(
    max(pcweProperties.getOrDefault<label>("monitorInterval", 1), 1)
);

// Auxiliary theta = D(psi)/Dt, allocated once and reused every step
// (the monitor used to construct it inside the time loop)
volScalarField theta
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
);

// ---------------------------------------------------------------------
// Optional mean-flow velocity for the convective correction (D1)
//   D/Dt = d/dt + Ubar.grad
//   D2psi/Dt2 = d2psi/dt2 + 2 Ubar.grad(dpsi/dt) + Ubar.grad(Ubar.grad(psi))
// Ubar is read when 0/Ubar (or <time>/Ubar) exists; otherwise the solver
// runs the static-medium form.
// ---------------------------------------------------------------------
autoPtr<volVectorField> UbarPtr;
{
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
        UbarPtr.reset(new volVectorField(UbarHeader, mesh));
        Info<< "Convective correction: reading mean velocity Ubar"
            << " (max |Ubar| = " << gMax(mag(UbarPtr().primitiveField()))
            << " m/s)" << endl;
    }
    else
    {
        Info<< "Convective correction: no Ubar field -> static medium"
            << endl;
    }
}

volVectorField UbarZero
(
    IOobject
    (
        "UbarZero", runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE, false
    ),
    mesh,
    dimensionedVector("UbarZero", dimVelocity, Zero)
);

const volVectorField& Ubar = UbarPtr.valid() ? UbarPtr() : UbarZero;

// Face flux of the mean flow, used by the skew-symmetric form
//   0.5[ U.grad(q) + div(U q) ]
surfaceScalarField phiConv
(
    IOobject
    (
        "phiConv", runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE, false
    ),
    fvc::interpolate(Ubar) & mesh.Sf()
);

const word convectionScheme
(
    pcweProperties.getOrDefault<word>("convectionScheme", "skew")
);

// Explicit convective correction (zero when Ubar is absent)
volScalarField convCorrection
(
    IOobject
    (
        "convCorrection", runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE, false
    ),
    mesh,
    dimensionedScalar("convCorrection", dimArea/pow3(dimTime), Zero)
);

#include "pmlFields.H"

#include "createFvOptions.H"
