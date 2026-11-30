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

    libPCWE is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with libPCWE.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::pcweTimeInterpolation

Description
    Time interpolation of volumetric source-field snapshots.

    Snapshot storage modes:

    1. dataDir mode (default): snapshots stored as

           <dataDir>/<time>/<fieldName>

       (written e.g. by the pcweMapSources utility).  Fields are read
       with an absolute instance path - serial runs only.

    2. timeDirs mode (useCaseTimeDirs = true): snapshots stored as
       ordinary case time directories

           <case>/<time>/<fieldName>

       Fields are read through the mesh registry with a relative time
       instance, which resolves to processorN/<time>/<fieldName> in
       parallel - this is the mode used by parallel pcweFoam runs
       (after decomposePar has distributed the snapshot time dirs).

    The interpolation at the requested time t uses

    - linear   : 2-point Lagrange (bracketing snapshots)
    - cubic    : 4-point Lagrange (2 before / 2 after, clamped at the
                 ends of the sequence; falls back to linear/constant
                 outside the data range)

    Only the active interpolation window (up to 4 fields) is held in
    memory; fields are (re)loaded on demand when the window slides.

    Typical use inside a solver time loop:

        pcweTimeInterpolation interp(mesh, dataDir, "source", "cubic");
        ...
        source == interp.value(runTime.timeOutputValue());

SourceFiles
    pcweTimeInterpolation.C

\*---------------------------------------------------------------------------*/

#ifndef pcweTimeInterpolation_H
#define pcweTimeInterpolation_H

#include "volFields.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class pcweTimeInterpolation Declaration
\*---------------------------------------------------------------------------*/

class pcweTimeInterpolation
{
public:

    // Interpolation order
    enum orderType
    {
        LINEAR,
        CUBIC
    };


private:

    // Private Data

        //- Mesh
        const fvMesh& mesh_;

        //- Directory holding <time> sub-directories
        fileName dataDir_;

        //- Field name inside each <time> directory
        word fieldName_;

        //- Interpolation order
        orderType order_;

        //- Use case time-directories instead of a dedicated data dir
        //  (parallel-safe reads via the mesh registry)
        bool useCaseTimeDirs_;

        //- Sorted snapshot times
        scalarList times_;

        //- Original directory names for times_ (exact on-disk names)
        wordList timeNames_;

        //- Current interpolation window (ascending snapshot indices)
        labelList windowIdx_;

        //- Times of the current window: windowTimes_[i] <-> windowIdx_[i]
        scalarList windowTimes_;

        //- Snapshot cache (ring): cacheIdx_[s] = snapshot index, or -1
        labelList cacheIdx_;

        //- Cached snapshot fields (parallel to cacheIdx_)
        PtrList<volScalarField> cache_;

        //- Result field (reused across calls)
        mutable autoPtr<volScalarField> result_;

        //- Dimensions of the loaded field (taken from the first snapshot)
        dimensionSet dims_;

        //- Behaviour past the last snapshot: error | hold | zero
        word outOfRange_;


    // Private Member Functions

        //- Scan dataDir_ for snapshot times
        void scanTimes();

        //- Read snapshot i and return a newly allocated field
        volScalarField* loadSnapshotPtr(const label i) const;

        //- Make sure every snapshot of a idx is in the cache (evicting
        //  entries that are no longer required), then set the window
        void ensureCached(const labelList& idx);

        //- Access a cached snapshot
        const volScalarField& cachedField(const label id) const;

        //- Make sure the window covers the requested time
        void selectWindow(const scalar t);

        //- Lagrange weights for the current window at time t
        tmp<scalarField> lagrangeWeights(const scalar t) const;

        //- No copy construct
        pcweTimeInterpolation(const pcweTimeInterpolation&) = delete;

        //- No copy assignment
        void operator=(const pcweTimeInterpolation&) = delete;


public:

    // Constructors

        //- Construct from components
        pcweTimeInterpolation
        (
            const fvMesh& mesh,
            const fileName& dataDir,
            const word& fieldName,
            const word& orderName = "cubic",
            const bool useCaseTimeDirs = false,
            const word& outOfRange = "error"
        );


    //- Destructor
    ~pcweTimeInterpolation() = default;


    // Member Functions

        //- Number of snapshots
        label nTimes() const
        {
            return times_.size();
        }

        //- First / last snapshot time
        scalar tFirst() const
        {
            return (times_.size() ? times_.first() : 0);
        }

        scalar tLast() const
        {
            return (times_.size() ? times_.last() : 0);
        }

        //- Snapshot times
        const scalarList& times() const
        {
            return times_;
        }

        //- Behaviour past the last snapshot
        const word& outOfRange() const
        {
            return outOfRange_;
        }

        //- Interpolated field at time t (const access to internal storage)
        const volScalarField& value(const scalar t) const;

        //- Interpolated field at time t, assigned into rhs
        void value(const scalar t, volScalarField& rhs) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
