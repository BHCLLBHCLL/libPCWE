/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

Application
    pcweFoam

Description
    Perturbed Convective Wave Equation (PCWE) aeroacoustics solver.

    Thin driver around Foam::pcweSolver (src/libPCWE/pcweSolver): the
    acoustic core is shared with the coupled in-situ solver
    (PCWE_DEV.md section 16).

    Source modes (constant/pcweProperties::source::type):
      none             - homogeneous start
      field            - mapped pcweSource snapshots (offline workflow)
      sinusoidalSphere - analytic verification source
      (external)       - pcweSolver::setSource() from a coupled solver

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "pcweSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Perturbed Convective Wave Equation (PCWE) aeroacoustics solver."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"

    // Acoustic core: fields, source configuration, monitor and observers
    pcweSolver solver(mesh, runTime);

    Info<< "\nStarting PCWE time loop\n" << endl;

    while (runTime.run())
    {
        // The explicit leapfrog evaluates the wave operator at the old time
        // level t^n, so the source must be sampled at t^n as well.  Sampling
        // it after ++runTime would introduce an O(dt) source-timing error
        // (first-order in time).
        solver.updateSource();

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        Info<< "Acoustic Courant Number max: " << solver.courant() << endl;

        // Optional adaptive time step (controlDict::adjustTimeStep)
        scalar adjustTimeStep = 0;
        scalar maxCo = 1;
        scalar maxDeltaT = GREAT;

        #include "readTimeControls.H"

        if (adjustTimeStep)
        {
            runTime.setDeltaT(min(solver.maxDeltaT(), maxDeltaT));
        }

        solver.advance();
        solver.computePa();
        solver.monitor();
        solver.writeVerification();
        solver.writeObservers();

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
