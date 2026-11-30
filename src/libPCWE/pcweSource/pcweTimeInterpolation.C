/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "pcweTimeInterpolation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

void Foam::pcweTimeInterpolation::scanTimes()
{
    times_.clear();
    timeNames_.clear();

    if (!useCaseTimeDirs_ && !isDir(dataDir_))
    {
        FatalErrorInFunction
            << "Source data directory " << dataDir_
            << " does not exist"
            << exit(FatalError);
    }

    const fileName scanRoot
    (
        useCaseTimeDirs_
      ? mesh_.time().rootPath()/mesh_.time().caseName()
      : dataDir_
    );

    const fileNameList dirs(readDir(scanRoot, fileName::Type::DIRECTORY));

    List<Tuple2<scalar, word>> pairs;
    for (const fileName& d : dirs)
    {
        if (!isFile(scanRoot/d/fieldName_))
        {
            continue;
        }

        scalar t = 0;
        try
        {
            t = std::stod(d);
        }
        catch (...)
        {
            continue;
        }

        pairs.append(Tuple2<scalar, word>(t, word(d)));
    }

    Foam::sort(pairs);

    times_.setSize(pairs.size());
    timeNames_.setSize(pairs.size());
    forAll(pairs, i)
    {
        times_[i] = pairs[i].first();
        timeNames_[i] = pairs[i].second();
    }

    if (!times_.size())
    {
        FatalErrorInFunction
            << "No snapshots <time>/" << fieldName_
            << " found below " << scanRoot
            << exit(FatalError);
    }

    Info<< "pcweTimeInterpolation: " << times_.size()
        << " source snapshots in [" << times_.first() << ", "
        << times_.last() << "] s"
        << " (order: " << (order_ == LINEAR ? "linear" : "cubic") << ")"
        << endl;
}


Foam::volScalarField* Foam::pcweTimeInterpolation::loadSnapshotPtr
(
    const label i
) const
{
    const fileName instance
    (
        useCaseTimeDirs_
      ? fileName(timeNames_[i])
      : fileName(dataDir_/timeNames_[i])
    );

    return new volScalarField
    (
        IOobject
        (
            fieldName_,
            instance,
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh_
    );
}


void Foam::pcweTimeInterpolation::ensureCached(const labelList& idx)
{
    for (const label id : idx)
    {
        if (cacheIdx_.contains(id))
        {
            continue;
        }

        // Prefer a free slot
        label slot = -1;
        forAll(cacheIdx_, s)
        {
            if (cacheIdx_[s] < 0)
            {
                slot = s;
                break;
            }
        }

        // Otherwise evict the smallest cached index that is no longer needed
        if (slot < 0)
        {
            label best = -1;
            forAll(cacheIdx_, s)
            {
                if (!idx.contains(cacheIdx_[s]))
                {
                    if (best < 0 || cacheIdx_[s] < cacheIdx_[best])
                    {
                        best = s;
                    }
                }
            }
            slot = (best < 0) ? 0 : best;
        }

        // set() takes ownership and releases the previous entry
        cache_.set(slot, loadSnapshotPtr(id));
        cacheIdx_[slot] = id;
    }
}


const Foam::volScalarField& Foam::pcweTimeInterpolation::cachedField
(
    const label id
) const
{
    forAll(cacheIdx_, s)
    {
        if (cacheIdx_[s] == id)
        {
            return cache_[s];
        }
    }

    FatalErrorInFunction
        << "Snapshot " << id << " is not in the cache" << exit(FatalError);

    return cache_[0];
}


void Foam::pcweTimeInterpolation::selectWindow(const scalar t)
{
    const label n = times_.size();

    if (n == 1)
    {
        if (!windowIdx_.size() || windowIdx_[0] != 0)
        {
            labelList idx(1, 0);
            ensureCached(idx);
            windowIdx_ = idx;
            windowTimes_.setSize(1);
            windowTimes_[0] = times_[0];
        }
        return;
    }

    // Bracket index: times_[i0] <= t < times_[i0+1]
    label i0 = n - 2;
    for (label i = 0; i < n - 1; ++i)
    {
        if (times_[i] <= t && t < times_[i + 1])
        {
            i0 = i;
            break;
        }
    }

    // Candidate window (sorted, deduplicated; clamped at the ends)
    labelList idx;
    if (order_ == CUBIC)
    {
        const label cand[4] =
        {
            max(i0 - 1, 0),
            i0,
            min(i0 + 1, n - 1),
            min(i0 + 2, n - 1)
        };

        for (const label c : cand)
        {
            if (!idx.contains(c))
            {
                idx.append(c);
            }
        }
    }
    else // LINEAR
    {
        idx.append(i0);
        if (!idx.contains(min(i0 + 1, n - 1)))
        {
            idx.append(min(i0 + 1, n - 1));
        }
    }

    // Rebuild only if the index set changed
    bool changed = (idx.size() != windowIdx_.size());
    if (!changed)
    {
        forAll(idx, i)
        {
            if (idx[i] != windowIdx_[i])
            {
                changed = true;
                break;
            }
        }
    }

    if (!changed)
    {
        return;
    }

    ensureCached(idx);

    windowIdx_ = idx;
    windowTimes_.setSize(idx.size());
    forAll(idx, i)
    {
        windowTimes_[i] = times_[idx[i]];
    }
}


tmp<scalarField> pcweTimeInterpolation::lagrangeWeights
(
    const scalar t
) const
{
    const label n = windowTimes_.size();

    auto tw = tmp<scalarField>::New(n);
    auto& w = tw.ref();

    for (label i = 0; i < n; ++i)
    {
        w[i] = 1.0;
        for (label j = 0; j < n; ++j)
        {
            if (i != j)
            {
                const scalar denom = windowTimes_[i] - windowTimes_[j];
                w[i] *= (t - windowTimes_[j])/denom;
            }
        }
    }

    return tw;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::pcweTimeInterpolation::pcweTimeInterpolation
(
    const fvMesh& mesh,
    const fileName& dataDir,
    const word& fieldName,
    const word& orderName,
    const bool useCaseTimeDirs,
    const word& outOfRangeName
)
:
    mesh_(mesh),
    dataDir_(dataDir),
    fieldName_(fieldName),
    order_(CUBIC),
    useCaseTimeDirs_(useCaseTimeDirs),
    times_(),
    timeNames_(),
    windowIdx_(),
    windowTimes_(),
    cacheIdx_(4, -1),
    cache_(4),
    result_(),
    dims_(dimless),
    outOfRange_("error")
{
    if (orderName == "linear")
    {
        order_ = LINEAR;
    }
    else if (orderName == "cubic")
    {
        order_ = CUBIC;
    }
    else
    {
        FatalErrorInFunction
            << "Unknown interpolation order " << orderName
            << ". Valid entries: linear, cubic"
            << exit(FatalError);
    }

    if (outOfRangeName == "error" || outOfRangeName == "hold" || outOfRangeName == "zero")
    {
        outOfRange_ = outOfRangeName;
    }
    else
    {
        FatalErrorInFunction
            << "Unknown outOfRange policy " << outOfRangeName
            << ". Valid entries: error, hold, zero"
            << exit(FatalError);
    }

    if (!useCaseTimeDirs_)
    {
        dataDir_.expand();
        if (!dataDir_.isAbsolute())
        {
            dataDir_ = mesh.time().rootPath()/mesh.time().caseName()/dataDir_;
        }
    }

    scanTimes();

    // Probe the first snapshot for its dimensions, then release it
    {
        autoPtr<volScalarField> first(loadSnapshotPtr(0));
        dims_.reset(first().dimensions());
    }
}


const volScalarField& pcweTimeInterpolation::value(const scalar t) const
{
    if (!result_)
    {
        result_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    fieldName_,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh_,
                dimensionedScalar(fieldName_, dims_, Zero)
            )
        );
    }

    volScalarField& res = result_();

    // No source data yet: do not hold the first snapshot back to t = 0
    if (t < times_.first())
    {
        res == dimensionedScalar(fieldName_, dims_, Zero);
        return res;
    }

    // Past the last snapshot: policy-controlled
    if (t > times_.last() + SMALL)
    {
        if (outOfRange_ == "error")
        {
            FatalErrorInFunction
                << "Requested source time " << t << " s is beyond the last"
                << " snapshot (" << times_.last() << " s)." << nl
                << "Available source window: [" << times_.first()
                << ", " << times_.last() << "] s." << nl
                << "Either shorten endTime or set" << nl
                << "    outOfRange  hold;   // or zero" << nl
                << "in the 'source' sub-dictionary of pcweProperties"
                << exit(FatalError);
        }
        else if (outOfRange_ == "zero")
        {
            res == dimensionedScalar(fieldName_, dims_, Zero);
            return res;
        }
        // "hold": clamp to the last snapshot below
    }

    const scalar tc = min(t, times_.last());

    const_cast<pcweTimeInterpolation&>(*this).selectWindow(tc);

    const auto w(lagrangeWeights(tc)());

    res == dimensionedScalar(fieldName_, dims_, Zero);

    forAll(windowIdx_, i)
    {
        res += w[i]*cachedField(windowIdx_[i]);
    }

    return res;
}


void pcweTimeInterpolation::value
(
    const scalar t,
    volScalarField& rhs
) const
{
    rhs == value(t);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
