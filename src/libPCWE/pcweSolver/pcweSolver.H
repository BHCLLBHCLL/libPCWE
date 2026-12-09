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
    Foam::pcweSolver

Description
    Reusable PCWE acoustic core: owns the acoustic potential, the acoustic
    pressure, the volumetric source and the auxiliary fields, and advances
    the wave equation by one time step.

    Extracted from pcweFoam (2026-12-01, P1 of the in-situ plan in
    PCWE_DEV.md section 16) so that the standalone solver and the coupled
    solver share one implementation.

SourceFiles
    pcweSolver.C

\*---------------------------------------------------------------------------*/

#ifndef pcweSolver_H
#define pcweSolver_H

#include "fvMesh.H"
#include "fvOptions.H"
#include "IOdictionary.H"
#include "OFstream.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"
#include "pcweTimeInterpolation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class pcweSolver Declaration
\*---------------------------------------------------------------------------*/

class pcweSolver
{
    // Private data

        //- Mesh (acoustic mesh)
        fvMesh& mesh;

        //- Time
        const Time& runTime;

        //- Acoustic properties dictionary
        IOdictionary pcweProperties;

        //- Ambient speed of sound [m/s]
        dimensionedScalar c0;

        //- Ambient density [kg/m^3]
        dimensionedScalar rho0;

        //- Sound speed squared field [m^2/s^2] (uniform unless 0/c is read)
        volScalarField cSqr;

        //- Optional mean density field (generalised PCWE when read)
        volScalarField rho;

        //- True when 0/rho is present (generalised PCWE: p = psi_t)
        bool variableDensity;

        //- Maximum acoustic Courant number
        scalar maxAcousticCo;

        //- Highest frequency of interest [Hz] (<= 0: not used)
        scalar fMax;

        //- Wave speed used in the Courant number
        scalar waveSpeed;

        //- Minimum / maximum cell size [m]
        scalar dxMin;
        scalar dxMax;

        //- Acoustic scalar potential [m^2/s]
        volScalarField psia;

        //- Acoustic pressure [Pa]
        volScalarField pa;

        //- Potential at t^{n-2} (third level for the BDF2 estimate of psi_t)
        volScalarField psiOld2;

        //- Volumetric source [m^2/s^3]
        volScalarField source;

        //- Auxiliary theta = D(psi)/Dt
        volScalarField theta;

        //- Monitor interval [steps]
        label monitorInterval;

        //- Finite volume options (sponges)
        fv::options& fvOptions_;

        //- Source configuration
        word sourceType;
        scalar sourceAmplitude;
        scalar sourceFrequency;
        vector sourceOrigin;
        scalar sourceSigma;
        scalar sourceDuration;
        scalar sourceRamp;
        vector sourceSeparation;
        vector sourceSeparation2;
        bool sourceWrite;

        //- Number of Laplacian smoothing passes applied to the source
        label sourceFilterPasses;
        autoPtr<pcweTimeInterpolation> sourceInterp;

        //- Optional Lighthill tensor (source::type lighthill)
        autoPtr<volSymmTensorField> lighthillT;

        //- Running time integral of the Lighthill pressure source
        autoPtr<volScalarField> lighthillS;



        //- Mean flow for the convective correction
        autoPtr<volVectorField> UbarPtr;
        volVectorField UbarZero;
        const volVectorField& Ubar;
        surfaceScalarField phiConv;
        word convectionScheme;

        //- Mean-flow formulation: "standard" or "withDivergence"
        word flowFormulation;

        volScalarField convCorrection;

        //- Manufactured-solution verification (MMS, 1D)
        bool verifyActive;
        label verifyInterval;
        scalar mmsAmplitude;
        scalar mmsKx;
        scalar mmsKy;
        scalar mmsOmega;
        scalar mmsU0;
        scalar mmsU1;
        scalar mmsA;
        scalar mmsB;
        autoPtr<OFstream> verifyFile;

        //- Split-field PML
        bool usePML;

        //- PML formulation: "splitField" (true PML) or "damping" (legacy)
        word pmlFormulation;
        autoPtr<volScalarField> psiaXPsl;
        autoPtr<volScalarField> psiaYPsl;
        autoPtr<volScalarField> psiaZPsl;
        autoPtr<volScalarField> psiaXOldPsl;
        autoPtr<volScalarField> psiaYOldPsl;
        autoPtr<volScalarField> psiaZOldPsl;
        autoPtr<volScalarField> sigmaXPsl;
        autoPtr<volScalarField> sigmaYPsl;
        autoPtr<volScalarField> sigmaZPsl;
        autoPtr<volTensorField> diagXPsl;
        autoPtr<volTensorField> diagYPsl;
        autoPtr<volTensorField> diagZPsl;

    // Private Member Functions

        //- Read the optional sound-speed field c (uniform c0 otherwise)
        static volScalarField readCSqr
        (
            fvMesh& mesh,
            const Time& runTime,
            const dimensionedScalar& c0
        );

        //- Read the optional density field rho (uniform rho0 otherwise)
        static volScalarField readRho
        (
            fvMesh& mesh,
            const Time& runTime,
            const dimensionedScalar& rho0
        );

        //- Read the optional mean-flow field (or build the MMS field)
        static autoPtr<volVectorField> readUbar
        (
            fvMesh& mesh,
            const Time& runTime,
            const dictionary& props
        );

        //- Create the split-field PML fields
        void initialisePML();

        //- Apply the initial condition from pcweProperties::initialisation
        void initialise();

        //- Disallow default bitwise copy construction
        pcweSolver(const pcweSolver&) = delete;

        //- Disallow default bitwise assignment
        void operator=(const pcweSolver&) = delete;


public:

    // Constructors

        //- Construct from mesh and time (reads constant/pcweProperties)
        pcweSolver(fvMesh& mesh, const Time& runTime);


    //- Destructor
    ~pcweSolver();


    // Member Functions

        //- Update the source field from the dictionary configuration
        //  (field / sinusoidalSphere / none)
        void updateSource();

        //- Set the source field directly (in-situ coupling)
        void setSource(const volScalarField& S);

        //- Set the Lighthill tensor directly (in-situ coupling)
        void setLighthillT(const volSymmTensorField& T);

        //- Apply the optional Laplacian source filter
        void applySourceFilter();

        //- Laplacian with harmonic-mean face coefficients (sharp interfaces)
        tmp<volScalarField> laplacianHarmonic
        (
            const volScalarField& gamma,
            const volScalarField& psi
        ) const;

        //- Advance the acoustic field by one time step
        void advance();

        //- Update the acoustic pressure from the potential
        void computePa();

        //- Energy/extremes monitor + NaN guard
        void monitor();

        //- Write the L2/Linf error against the manufactured solution
        void writeVerification();

        //- Write the observer time series
        void writeObservers();

        //- Maximum stable time step from the acoustic CFL
        scalar maxDeltaT() const;

        //- Acoustic Courant number for the current time step
        scalar courant() const;


    // Access

        const volScalarField& psiaField() const { return psia; }

        //- Non-const access (sub-cycling: save/restore the history)
        volScalarField& psiaRef() { return psia; }

        //- Overwrite the leapfrog history (psi^n, psi^{n-1})
        void setHistory
        (
            const volScalarField& psiN,
            const volScalarField& psiNm1
        )
        {
            psia.oldTime() == psiN;
            psia.oldTime().oldTime() == psiNm1;
        }
        volScalarField& psiaField() { return psia; }

        const volScalarField& paField() const { return pa; }
        volScalarField& paField() { return pa; }

        const volScalarField& sourceField() const { return source; }
        volScalarField& sourceField() { return source; }

        const IOdictionary& properties() const { return pcweProperties; }

        scalar c0Value() const { return c0.value(); }
        scalar rho0Value() const { return rho0.value(); }
        scalar maxAcousticCoValue() const { return maxAcousticCo; }
        scalar fMaxValue() const { return fMax; }
        scalar waveSpeedValue() const { return waveSpeed; }
        scalar dxMinValue() const { return dxMin; }
        scalar dxMaxValue() const { return dxMax; }

        const fvMesh& meshRef() const { return mesh; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
