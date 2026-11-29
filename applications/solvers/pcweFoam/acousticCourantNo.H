// Acoustic Courant number (PCWE_DEV.md, eq. 4.5)
//
//   Co = (|U| + c0) * deltaT / dx ,   dx = cbrt(V)
//
// M1 (no mean flow): |U| = 0. Reduced in parallel, printed per step.

scalar acousticCo = 0;

if (dxMin > 0)
{
    acousticCo = waveSpeed*runTime.deltaTValue()/dxMin;
}

Info<< "Acoustic Courant Number max: " << acousticCo << endl;
