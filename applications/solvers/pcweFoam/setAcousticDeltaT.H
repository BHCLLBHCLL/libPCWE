// Time-step control (PCWE_DEV.md, section 4.3)
//
// deltaT <= maxAcousticCo * dx_min / (|U| + c0)
// deltaT <= 1 / (20 fMax)   (if fMax is specified)
//
// Only active when controlDict requests adjustTimeStep; otherwise the
// fixed deltaT from controlDict is used (recommended for regression runs).

scalar adjustTimeStep = 0;
scalar maxCo = 1;
scalar maxDeltaT = GREAT;

#include "readTimeControls.H"

if (adjustTimeStep)
{
    scalar newDeltaT = maxAcousticCo*dxMin/waveSpeed;

    if (fMax > 0)
    {
        newDeltaT = min(newDeltaT, 1.0/(20.0*fMax));
    }

    newDeltaT = min(newDeltaT, maxDeltaT);

    runTime.setDeltaT(newDeltaT);
}
