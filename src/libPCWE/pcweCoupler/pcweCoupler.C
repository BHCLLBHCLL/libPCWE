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
#include "fvcReconstruct.H"
#include "fvcVolumeIntegrate.H"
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
            HashTable<word>(),
            wordList(),
            meshToMesh::procMapMethod::pmAABB,
            false   // normalise=false: raw overlap volumes
        )
    );

    mapAge_ = 0;

    Cold_.reset(new vectorField(mesh_.C().primitiveField()));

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
    fvMesh& mesh,
    Time& runTime,
    const dictionary& dict
)
:
    mesh_(mesh),
    runTime_(runTime),
    pName_(dict.getOrDefault<word>("pField", "p")),
    uName_(dict.getOrDefault<word>("uField", "U")),
    regionName_(dict.getOrDefault<word>("acousticRegion", "acoustic")),
    mapInterval_(dict.getOrDefault<label>("mapInterval", 1)),
    lighthill_(dict.getOrDefault<bool>("lighthill", false)),
    subCycles_(dict.getOrDefault<label>("subCycles", 1)),
    protectFields_
    (
        dict.getOrDefault<wordList>
        (
            "protectFields",
            wordList({"U", "p", "phi"})
        )
    ),
    conservativeSource_(dict.getOrDefault<bool>("conservativeSource", true)),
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
        // mesh velocity must cover exactly one step
        Cold_() = mesh_.C().primitiveField();
        return true;
    }

    const dimensionedScalar dtDim
    (
        "dt", dimTime, runTime_.deltaTValue()
    );

    // Source S = -(dp/dt + (U - Umesh).grad p)
    //
    //   dp/dt|_x = (p^n - p^{n-1})/dt - Umesh.grad p
    //   Dp/Dt    = dp/dt|_x + U.grad p
    //
    // On a moving mesh (U - Umesh) is the velocity relative to the mesh;
    // Umesh is reconstructed from the mesh flux "meshPhi" written by the
    // motion solver. For a static mesh Umesh = 0.
    const volVectorField gradP(fvc::grad(p)());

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
        -(p - pOld_())/dtDim - (U & gradP)
    );

    if (mesh_.dynamic())
    {
        // Mesh velocity at the cell centres from the centre displacement
        // (exact for the material derivative at a fixed point, and works
        // for any motion; no dependency on the motion solver internals)
        volVectorField Umesh
        (
            IOobject
            (
                "Umesh", runTime_.timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector("Umesh", dimVelocity, Zero)
        );

        Umesh.primitiveFieldRef() =
            (mesh_.C().primitiveField() - Cold_())/runTime_.deltaTValue();

        Cold_() = mesh_.C().primitiveField();

        S -= (Umesh & gradP);

        if (runTime_.timeIndex() <= 3)
        {
            Info<< "pcweCoupler: moving mesh, max|Umesh| = "
                << gMax(mag(Umesh.primitiveField())) << " m/s" << endl;
        }
    }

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
                HashTable<word>(),
                wordList(),
                meshToMesh::procMapMethod::pmAABB,
                false   // normalise=false: raw overlap volumes
            )
        );
    }

    if (runTime_.timeIndex() <= 3)
    {
        Info<< "pcweCoupler: mapping src -> acoustic" << endl;
    }

    if (lighthill_)
    {
        const IOdictionary pcweProps
        (
            IOobject
            (
                "pcweProperties", runTime_.constant(), acMeshPtr_(),
                IOobject::MUST_READ, IOobject::NO_WRITE
            )
        );
        const scalar rho0(pcweProps.get<scalar>("rho0"));

        const volVectorField& U(mesh_.lookupObject<volVectorField>(uName_));

        // Lighthill tensor of the incompressible flow: T = rho0 u (x) u
        volSymmTensorField T
        (
            IOobject
            (
                "T", runTime_.timeName(), mesh_,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            rho0*sqr(U)
        );

        volSymmTensorField Tac(mapper_->mapSrcToTgt(T)());

        // Locally conservative projection (same as the scalar source)
        const scalarField& Vt = acMeshPtr_().V();
        symmTensorField& Tc = Tac.primitiveFieldRef();

        forAll(Tc, i)
        {
            Tc[i] /= Vt[i];
        }

        Tac.correctBoundaryConditions();

        solver_->setLighthillT(Tac);

        if (runTime_.timeIndex() <= 3)
        {
            scalar maxTxx = 0;
            const symmTensorField& Tc2 = Tac.primitiveField();

            forAll(Tc2, i)
            {
                maxTxx = max(maxTxx, mag(Tc2[i].xx()));
            }

            const volScalarField TxxF(T.component(symmTensor::XX)());
            const volScalarField TxxA(Tac.component(symmTensor::XX)());
            const scalar srcInt(fvc::domainIntegrate(TxxF).value());
            const scalar tgtInt(fvc::domainIntegrate(TxxA).value());

            Info<< "pcweCoupler: Lighthill tensor mapped, max|Txx| = "
                << maxTxx << ", Txx integrals flow = " << srcInt
                << ", acoustic = " << tgtInt << endl;
        }
    }
    else
    {
    volScalarField Sac(mapper_->mapSrcToTgt(S)());

    // Locally conservative projection: the unnormalised mapping returns
    //   sum_i V_iT S_i  (overlap volume times source);
    // dividing by the target cell volume gives
    //   S_T = (1/V_T) sum_i V_iT S_i,
    // so that V_T S_T equals the source integral over the target cell and
    // the total source strength is preserved cell by cell.
    {
        const scalarField& Vt = acMeshPtr_().V();
        scalarField& si = Sac.primitiveFieldRef();

        forAll(si, i)
        {
            si[i] /= Vt[i];
        }

        Sac.correctBoundaryConditions();
    }

    if (runTime_.timeIndex() <= 3)
    {
        Info<< "pcweCoupler: mapped, max|Sac| = "
            << gMax(mag(Sac.primitiveField())) << endl;
    }

    // The volume-weighted mapping is integral-conserving when the acoustic
    // region covers the flow region; enforce it explicitly and report the
    // residual (this also guards against partial coverage).
    if (conservativeSource_)
    {
        const boundBox& fb = mesh_.bounds();
        const boundBox& ab = acMeshPtr_().bounds();

        bool covers = true;
        for (direction cmpt = 0; cmpt < 3; ++cmpt)
        {
            covers =
                covers
             && ab.min()[cmpt] <= fb.min()[cmpt]
             && ab.max()[cmpt] >= fb.max()[cmpt];
        }

        const scalar srcInt(fvc::domainIntegrate(S).value());
        const scalar tgtInt(fvc::domainIntegrate(Sac).value());

        if (covers && mag(tgtInt) > VSMALL)
        {
            const scalar scale(srcInt/tgtInt);
            Sac *= scale;

            if (runTime_.timeIndex() <= 3)
            {
                Info<< "pcweCoupler: conservative source, flow = "
                    << srcInt << ", acoustic = " << tgtInt
                    << ", scale = " << scale << endl;
                Info<< "pcweCoupler: scaled acoustic = "
                    << fvc::domainIntegrate(Sac).value() << endl;
            }
        }
        else if (runTime_.timeIndex() <= 3)
        {
            Info<< "pcweCoupler: acoustic region does not cover the flow"
                << " region - source integral not rescaled (flow = "
                << srcInt << ", acoustic = " << tgtInt << ")" << endl;
        }
    }

    solver_->setSource(Sac);
    }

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

    if (runTime_.timeIndex() <= 3)
    {
        Info<< "pcweCoupler: advancing acoustics" << endl;
    }

    if (subCycles_ > 1)
    {
        // Sub-cycle the acoustics.  The flow fields are checked out of the
        // registry so the repeated storeOldTimes of ++runTime does not shift
        // their history; the acoustic leapfrog history is restored around
        // every sub-step.
        const volScalarField psiK(solver_->psiaField());
        const volScalarField psiKm1(solver_->psiaField().oldTime());

        DynamicList<regIOobject*> protectedObjs;

        for (const word& name : protectFields_)
        {
            regIOobject* obj = mesh_.findObject<regIOobject>(name);

            if (obj && mesh_.objectRegistry::checkOut(*obj))
            {
                protectedObjs.append(obj);
            }
        }

        runTime_.subCycle(subCycles_);

        volScalarField psiPrev(psiK);
        volScalarField psiPrev2(psiKm1);

        for (label sub = 0; sub < subCycles_; ++sub)
        {
            ++runTime_;

            solver_->setHistory(psiPrev, psiPrev2);
            solver_->advance();

            psiPrev2 = psiPrev;
            psiPrev = solver_->psiaRef();
        }

        runTime_.endSubCycle();

        solver_->setHistory(psiPrev, psiPrev2);

        forAll(protectedObjs, i)
        {
            mesh_.objectRegistry::checkIn(*protectedObjs[i]);
        }

        if (runTime_.timeIndex() <= 3)
        {
            Info<< "pcweCoupler: " << subCycles_ << " acoustic sub-cycles"
                << endl;
        }
    }
    else
    {
        solver_->advance();
    }

    solver_->computePa();
    solver_->monitor();
    solver_->writeObservers();

    if (runTime_.timeIndex() <= 3)
    {
        Info<< "pcweCoupler: acoustic step done" << endl;
    }

    pOld_() == p;
    ++mapAge_;

    return true;
}


// ************************************************************************* //
