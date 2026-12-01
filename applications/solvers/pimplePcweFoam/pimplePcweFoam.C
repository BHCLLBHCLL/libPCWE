/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | libPCWE: in-situ aeroacoustics for OpenFOAM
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

Application
    pimplePcweFoam

Description
    pimpleFoam plus one in-situ PCWE acoustic step per flow time step.

    The flow is advanced by the standard PIMPLE algorithm (the pimpleFoam
    include files are used unchanged); after the PIMPLE loop the function
    objects are executed, which is where pcweInSitu computes the source
    from the flow that has just been computed, maps it onto the acoustic
    region mesh and advances the acoustic solver.

    The only difference to pimpleFoam is the
        runTime.functionObjects().execute();
    call: the stock solvers in v2412 execute function objects only when
    the time loop exits (Time.C:797).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"
#include "pcweCoupler.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient incompressible solver with in-situ PCWE acoustics."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createUfIfPresent.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    turbulence->validate();

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // Optional in-situ PCWE acoustics (controlDict::pcweInSitu)
    autoPtr<pcweCoupler> pcwePtr;
    {
        const dictionary& pcweDict
        (
            runTime.controlDict().subOrEmptyDict("pcweInSitu")
        );

        if (!pcweDict.empty())
        {
            pcwePtr.reset(new pcweCoupler(mesh, runTime, pcweDict));
        }
        else
        {
            Info<< "No pcweInSitu dictionary: acoustics disabled" << endl;
        }
    }

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        phi = mesh.Sf() & Uf();

                        #include "correctPhi.H"

                        fvc::makeRelative(phi, U);
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                laminarTransport.correct();
                turbulence->correct();
            }
        }

        // --- In-situ PCWE acoustics (pcweInSitu function object)
        //     Uses the flow that has just been computed; no external data.
        if (pcwePtr.valid())
        {
            pcwePtr->execute();
        }

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
