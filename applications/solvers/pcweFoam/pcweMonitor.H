// PCWE runtime monitor (PCWE_DEV.md, section 4.8)
//
// Per-step diagnostics:
//   - discrete acoustic energy (eq. 4.10)
//   - extremal |psi|, |pa|
//   - NaN/Inf guard with fatal stop
//
// Output: postProcessing/pcweMonitor/monitor.dat (master rank only)

// theta = D(psi)/Dt; leapfrog-consistent centered difference
// (the 2-level centered form matches the leapfrog conserved invariant;
//  the 3-level BDF form used for the output field pa is NOT invariant)
volScalarField theta
(
    IOobject
    (
        "theta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimArea/sqr(dimTime)
);

if (runTime.timeIndex() >= 2)
{
    theta == (psia - psia.oldTime().oldTime())/(2.0*runTime.deltaT());
}
else
{
    theta == pa/rho0;
}

// Discrete energy (eq. 4.10); sums reduced in parallel by gSum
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

const scalar maxPsi = gMax(mag(psia.primitiveField()));
const scalar maxPa  = gMax(mag(pa.primitiveField()));

// NaN / Inf guard
if (!finite(maxPsi) || !finite(maxPa))
{
    FatalErrorIn("pcweFoam")
        << "Non-finite solution detected: max|psia| = " << maxPsi
        << ", max|pa| = " << maxPa
        << " at time " << runTime.timeName()
        << abort(FatalError);
}

// Reference energy (first call)
static scalar energy0 = -1;
if (energy0 < 0)
{
    energy0 = (energy > 0) ? energy : 1;
}

// One-line-per-step monitor file (master only)
if (Pstream::master())
{
    static autoPtr<OFstream> monitorFile;

    if (!monitorFile)
    {
        const fileName monitorPath
        (
            mesh.time().rootPath()
           /mesh.time().caseName()
           /"postProcessing/pcweMonitor"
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
