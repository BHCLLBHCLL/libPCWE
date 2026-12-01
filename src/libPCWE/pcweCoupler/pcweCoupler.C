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

#include "pcweCoupler.H"
#include "fvcGrad.H"
#include "fvcDdt.H"
#include "polyMesh.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::pcweCoupler::initialise()
{
    Info<< "pcweCoupler: creating acoustic region \"" << regionName_
        << "\"" << endl;

    acMeshPtr_.reset
    (
        new fvMesh
        (
            IOobject
            (
                regionName_,
                runTime_.timeName(),
                runTime_,
                IOobject::MUST_READ
            )
        )
    );

    solver_.reset(new pcweSolver(acMeshPtr_(), runTime_));

    mapper_.reset
    (
        new meshToMesh
        (
            mesh_,
            acMeshPtr_(),
            meshToMesh::interpolationMethod::imCellVolumeWeight,
            meshToMesh::procMapMethod::pmAABB,
            false   // interpAllPatches: cell values only
        )
    );

    mapAge_ = 0;

    const volScalarField& p(mesh_.lookupObject<volScalarField>(pName_));

    pOld_.reset
    (
        new volScalarField
        (
            IOobject
            (
                pName_ + "OldPcwe",
                runTime_.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            p
        )
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pcweCoupler::pcweCoupler
(
    const fvMesh& mesh,
    const Time& runTime,
    const dictionary& dict
)
:
    mesh_(mesh),
    runTime_(runTime),
    pName_(dict.getOrDefault<word>("pField", "p")),
    uName_(dict.getOrDefault<word>("uField", "U")),
    regionName_(dict.getOrDefault<word>("acousticRegion", "acoustic")),
    mapInterval_(dict.getOrDefault<label>("mapInterval", 1)),
    mapAge_(0)
{
    initialise();
}


// * * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * //

Foam::pcweCoupler::~pcweCoupler()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::pcweCoupler::execute()
{
    const volScalarField& p(mesh_.lookupObject<volScalarField>(pName_));
    const volVectorField& U(mesh_.lookupObject<volVectorField>(uName_));

    if (runTime_.timeIndex() <= 1)
    {
        pOld_() == p;
        return true;
    }

    const dimensionedScalar dtDim
    (
        "dt", dimTime, runTime_.deltaTValue()
    );

    // Source S = -(dp/dt + (U - Umesh).grad p); v1: static mesh only
    volScalarField S
    (
        IOobject
        (
            "pcweSourceInSitu",
            runTime_.timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        -(p - pOld_())/dtDim - (U & fvc::grad(p))
    );

    if
    (
        !mapper_.valid()
     || (mapInterval_ > 0 && (mapAge_ % mapInterval_) == 0)
    )
    {
        mapper_.reset
        (
            new meshToMesh
            (
                mesh_,
                acMeshPtr_(),
                meshToMesh::interpolationMethod::imCellVolumeWeight,
                meshToMesh::procMapMethod::pmAABB,
                false   // interpAllPatches: cell values only
            )
        );
    }

    volScalarField Sac(mapper_->mapSrcToTgt(S)());

    solver_->setSource(Sac);

    const scalar co = solver_->courant();

    if (co > solver_->maxAcousticCoValue())
    {
        FatalErrorInFunction
            << "Acoustic Courant number " << co
            << " exceeds maxAcousticCo "
            << solver_->maxAcousticCoValue() << nl
            << "Reduce the flow time step to " << solver_->maxDeltaT()
            << " s or refine the acoustic mesh."
            << exit(FatalError);
    }

    solver_->advance();
    solver_->computePa();
    solver_->monitor();
    solver_->writeObservers();

    pOld_() == p;
    ++mapAge_;

    return true;
}


// ************************************************************************* //
