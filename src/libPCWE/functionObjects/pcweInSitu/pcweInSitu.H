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

Class
    Foam::functionObjects::pcweInSitu

Description
    In-situ PCWE acoustics for an incompressible flow solver.

    Every flow time step it

      1. computes the PCWE source  S = -(dp/dt + (U - Umesh) . grad p)
         on the flow mesh (p in the solver's units),
      2. maps S onto a separate acoustic mesh (region "acoustic",
         constant/acoustic/polyMesh) with meshToMesh,
      3. advances the acoustic solver (Foam::pcweSolver) by one step.

    The acoustic mesh must satisfy the acoustic CFL at the flow time step;
    the function object aborts otherwise.

    Usage (system/controlDict of a pimpleFoam case):

    \verbatim
    functions
    {
        pcwe
        {
            type            pcweInSitu;
            libs            ("libPCWE.so");

            pField          p;          // pressure field name
            uField          U;          // velocity field name
            acousticRegion  acoustic;   // region name
            mapInterval     1;          // rebuild the mapping every N steps
        }
    }
    \endverbatim

SourceFiles
    pcweInSitu.C

\*---------------------------------------------------------------------------*/

#ifndef pcweInSitu_H
#define pcweInSitu_H

#include "fvMeshFunctionObject.H"
#include "fvMesh.H"
#include "volFields.H"
#include "meshToMesh.H"
#include "autoPtr.H"
#include "pcweSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                         Class pcweInSitu Declaration
\*---------------------------------------------------------------------------*/

class pcweInSitu
:
    public functionObjects::fvMeshFunctionObject
{
    // Private data

        //- Pressure / velocity field names
        word pName_;
        word uName_;

        //- Acoustic mesh region name
        word regionName_;

        //- Mapping rebuild interval [steps]
        label mapInterval_;

        //- Acoustic mesh
        autoPtr<fvMesh> acMeshPtr_;

        //- Acoustic solver on the acoustic mesh
        autoPtr<pcweSolver> solver_;

        //- Flow -> acoustic mapping
        autoPtr<meshToMesh> mapper_;

        //- Previous pressure (for the time derivative)
        autoPtr<volScalarField> pOld_;

        //- Mapping rebuild counter
        label mapAge_;

    // Private Member Functions

        //- Create the acoustic mesh, solver and mapping
        void initialise();

        //- Disallow default bitwise copy construction
        pcweInSitu(const pcweInSitu&) = delete;

        //- Disallow default bitwise assignment
        void operator=(const pcweInSitu&) = delete;


public:

    //- Runtime type information
    TypeName("pcweInSitu");


    // Constructors

        //- Construct from the time, name and dictionary
        pcweInSitu
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    virtual ~pcweInSitu();


    // Member Functions

        //- Execute: advance the acoustics by one flow step
        virtual bool execute();

        //- Write: nothing extra (the acoustic fields are registered)
        virtual bool write();

        //- Read the dictionary
        virtual bool read(const dictionary& dict);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
