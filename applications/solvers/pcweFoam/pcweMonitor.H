// PCWE runtime monitor (PCWE_DEV.md, sections 4.8 and 12.3)
//
//  - every step      : cheap NaN/Inf guard on |psi|
//  - every N steps   : discrete acoustic energy (eq. 4.10), extremes and
//                      one line in postProcessing/pcweMonitor/monitor.dat
//                      (N = monitorInterval, default 1)
//
// The auxiliary field theta and the monitor file are created once, so the
// per-step cost is dominated by the solver itself.

const scalar maxPsi = gMax(mag(psia.primitiveField()));

if (!finite(maxPsi))
{
    FatalErrorIn("pcweFoam")
        << "Non-finite psi detected: max|psia| = " << maxPsi
        << " at time " << runTime.timeName()
        << abort(FatalError);
}

const bool monitorNow
(
    monitorInterval <= 1
 || (runTime.timeIndex() % monitorInterval) == 0
);

if (monitorNow)
{
    // theta = D(psi)/Dt; the centred difference matches the leapfrog
    // invariant (the 3-level BDF form used for pa is not invariant)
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
        FatalErrorIn("pcweFoam")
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
}