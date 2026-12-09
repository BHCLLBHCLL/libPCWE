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
    Foam::pcweCoupler

Description
    One-way flow -> acoustics coupler for in-situ runs.

    Every flow time step:
      1. S = -(dp/dt + U.grad p) on the flow mesh,
      2. meshToMesh of S onto the acoustic region mesh,
      3. advance the acoustic solver by the flow time step.

    Used directly by pimplePcweFoam (the function-object route is not
    usable in v2412: the stock solvers execute function objects only when
    the time loop exits).

SourceFiles
    pcweCoupler.C

\*---------------------------------------------------------------------------*/

#ifndef pcweCoupler_H
#define pcweCoupler_H

#include "fvMesh.H"
#include "volFields.H"
#include "meshToMesh.H"
#include "autoPtr.H"
#include "pcweSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class pcweCoupler Declaration
\*---------------------------------------------------------------------------*/

class pcweCoupler
{
    // Private data

        fvMesh& mesh_;
        Time& runTime_;

        word pName_;
        word uName_;
        word regionName_;
        label mapInterval_;

        //- Use the Lighthill tensor source instead of the pressure source
        bool lighthill_;

        //- Acoustic sub-steps per flow step
        label subCycles_;

        //- Flow fields whose old-time history must not be shifted
        wordList protectFields_;

        //- Rescale the mapped source to preserve its volume integral
        bool conservativeSource_;

        autoPtr<fvMesh> acMeshPtr_;
        autoPtr<pcweSolver> solver_;
        autoPtr<meshToMesh> mapper_;
        autoPtr<volScalarField> pOld_;
        autoPtr<vectorField> Cold_;
        label mapAge_;

    // Private Member Functions

        void initialise();

        pcweCoupler(const pcweCoupler&) = delete;
        void operator=(const pcweCoupler&) = delete;


public:

    // Constructors

        pcweCoupler
        (
            fvMesh& mesh,
            Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    ~pcweCoupler();


    // Member Functions

        //- Advance the acoustics by one flow time step
        bool execute();

        //- Access to the acoustic solver
        const pcweSolver& solver() const { return solver_(); }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
