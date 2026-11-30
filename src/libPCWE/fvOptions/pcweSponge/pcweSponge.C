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

\*---------------------------------------------------------------------------*/

#include "pcweSponge.H"
#include "fvMesh.H"
#include "fvMatrices.H"
#include "fvmSup.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(pcweSponge, 0);
    addToRunTimeSelectionTable(option, pcweSponge, dictionary);
}
}


// * * * * * * * * * * Protected Member Functions * * * * * * * * * * * * * //

void Foam::fv::pcweSponge::setRamp()
{
    // Start from zero everywhere; only the selected cells get a ramp
    ramp_.primitiveFieldRef() = 0.0;

    const vectorField& Cf = mesh_.C();

    if (geometry_ == RADIAL)
    {
        forAll(cells_, i)
        {
            const label celli = cells_[i];
            const scalar d = mag(Cf[celli] - x0_);

            if (d > r2_)
            {
                ramp_[celli] = 1.0;
            }
            else if (d > r1_)
            {
                const scalar s = (d - r1_)/(r2_ - r1_);
                ramp_[celli] = pow(s, nRamp_);
            }
        }
    }
    else // NORMAL: distance from the patch plane along its outward normal
    {
        const auto& pbm = mesh_.boundaryMesh();
        if (pbm.findIndex(patchName_) < 0)
        {
            FatalIOErrorInFunction(dict_)
                << "Patch " << patchName_ << " not found in mesh"
                << exit(FatalIOError);
        }
        const polyPatch& pp = pbm[patchName_];

        // In a decomposed mesh a rank may own no face of the patch;
        // nothing to build there (the layer is empty on that rank)
        if (pp.size() > 0)
        {
            // Area-weighted plane of the patch (planar-patch assumption).
            // NOTE boundary faceAreas() point OUT of the domain, so the
            // signed distance n.(C - xref) is NEGATIVE for interior cells.
            const vectorField& Sf = pp.faceAreas();
            const vectorField& Cfp = pp.faceCentres();

            vector n(Zero);
            point xref(Zero);
            scalar Atot(0);

            forAll(Sf, i)
            {
                n += Sf[i];
                xref += mag(Sf[i])*Cfp[i];
                Atot += mag(Sf[i]);
            }

            if (Atot <= VSMALL || mag(n) <= VSMALL)
            {
                FatalIOErrorInFunction(dict_)
                    << "Degenerate patch " << patchName_
                    << " (zero area or zero net normal)"
                    << exit(FatalIOError);
            }

            n /= mag(n);
            xref /= Atot;

            // Planarity check: strongly curved patches must use the radial
            // geometry instead (this branch assumes a single plane)
            scalar maxDev(0);
            forAll(Cfp, i)
            {
                maxDev = max(maxDev, mag(n & (Cfp[i] - xref)));
            }

            if (maxDev > 0.05*thickness_)
            {
                WarningInFunction
                    << "Patch " << patchName_ << " deviates " << maxDev
                    << " m from its area-weighted plane; the normal sponge"
                    << " layer is an approximation. Use geometry radial for"
                    << " strongly curved patches." << endl;
            }

            // Signed distance (negative inside); ramp 0 at the inner edge
            // (|d| = thickness) up to 1 at the patch (d = 0)
            forAll(cells_, i)
            {
                const label celli = cells_[i];
                const scalar d = n & (Cf[celli] - xref);

                if (d < 0 && d > -thickness_)
                {
                    const scalar s = 1.0 + d/thickness_;
                    ramp_[celli] = pow(s, nRamp_);
                }
            }
        }
    }

    ramp_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

Foam::fv::pcweSponge::pcweSponge
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::cellSetOption(name, modelType, dict, mesh),
    ramp_
    (
        mesh_.newIOobject(IOobject::scopedName(name_, "ramp")),
        mesh_,
        scalar(0),
        dimless,
        fvPatchFieldBase::zeroGradientType()
    ),
    sigmaMax_(0),
    geometry_(RADIAL),
    x0_(Zero),
    r1_(0),
    r2_(0),
    patchName_(word::null),
    thickness_(0),
    nRamp_(2),
    profile_("quadratic"),
    rampTimeIndex_(-1),
    sigmaDt_
    (
        mesh_.newIOobject(IOobject::scopedName(name_, "sigmaDt")),
        mesh_,
        dimensionedScalar("sigmaDt", dimless/sqr(dimTime), Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    damping_
    (
        mesh_.newIOobject(IOobject::scopedName(name_, "damping")),
        mesh_,
        dimensionedScalar("damping", dimArea/pow3(dimTime), Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    sigmaDtCached_(-1)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * //

bool Foam::fv::pcweSponge::read(const dictionary& dict)
{
    if (!fv::cellSetOption::read(dict))
    {
        return false;
    }

    // IMPORTANT: v2412 base classes do NOT read the generic "fields"
    // entry; each option must populate fieldNames_ itself
    // (cf. acousticDampingSource::read)
    if (!dict.readIfPresent("fields", fieldNames_))
    {
        fieldNames_.resize(1);
        fieldNames_.first() = "psia";
    }
    fv::option::resetApplied();

    sigmaMax_ = dict.get<scalar>("sigmaMax");

    const word geometryName(dict.get<word>("geometry"));
    if (geometryName == "radial")
    {
        geometry_ = RADIAL;
        x0_ = dict.get<vector>("origin");
        r1_ = dict.get<scalar>("radius1");
        r2_ = dict.get<scalar>("radius2");
    }
    else if (geometryName == "normal")
    {
        geometry_ = NORMAL;
        patchName_ = dict.get<word>("patch");
        thickness_ = dict.get<scalar>("thickness");
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown geometry type " << geometryName
            << ". Valid entries: radial, normal"
            << exit(FatalIOError);
    }

    profile_ = dict.getOrDefault<word>("profile", "quadratic");

    if (profile_ == "linear")
    {
        nRamp_ = 1;
    }
    else if (profile_ == "quadratic")
    {
        nRamp_ = 2;
    }
    else if (profile_ == "exponential")
    {
        nRamp_ = 3;   // cubic approximates exponential ramp
    }
    else if (profile_ == "power")
    {
        nRamp_ = dict.get<scalar>("nRamp");
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Unknown profile " << profile_
            << ". Valid entries: linear, quadratic, exponential, power"
            << exit(FatalIOError);
    }

    setRamp();
    sigmaDtCached_ = -1;

    return true;
}


void Foam::fv::pcweSponge::addSup
(
    fvMatrix<scalar>& eqn,
    const label fieldI
)
{
    const volScalarField& psi = eqn.psi();

    // Moving meshes: the layer geometry follows the mesh, so rebuild the
    // ramp once per time step when the mesh is changing (C9)
    if
    (
        mesh_.changing()
     && rampTimeIndex_ != mesh_.time().timeIndex()
    )
    {
        setRamp();
        rampTimeIndex_ = mesh_.time().timeIndex();
    }

    // Fully explicit backward-Euler damping: sigma*(psi^n - psi^{n-1})/dt
    // added to the RHS of the wave equation.
    //
    // NOTE (OpenFOAM time bookkeeping): during equation assembly the
    // current field slot holds the UNKNOWN psi^{n+1} (its numerical
    // content still equals psi^n), and the KNOWN history levels are
    // psi.oldTime() = psi^n and psi.oldTime().oldTime() = psi^{n-1}.
    // Hence the time derivative must be formed from the two history
    // levels, NOT from (psi - psi.oldTime()) which is identically zero.
    //
    // The explicit form is leapfrog-compatible; semi-implicit/centered
    // damping feeds the leapfrog computational mode and diverges.
    //
    // Performance (2026-11-30, batch B): sigma/dt and the damping term are
    // cached as member fields. Constructing them inside addSup allocated
    // two full fields per sponge per time step (17 MB each on the fan mesh).

    const scalar dtInv(1.0/mesh().time().deltaTValue());

    if (sigmaDtCached_ != dtInv)
    {
        sigmaDt_ ==
            ramp_*dimensionedScalar
            (
                "sigmaDt", dimless/sqr(dimTime), sigmaMax_*dtInv
            );

        sigmaDtCached_ = dtInv;
    }

    const volScalarField& psiN(psi.oldTime());
    const volScalarField& psiNm1(psi.oldTime().oldTime());

    damping_.primitiveFieldRef() =
        sigmaDt_.primitiveField()
       *(psiN.primitiveField() - psiNm1.primitiveField());

    forAll(damping_.boundaryField(), patchi)
    {
        damping_.boundaryFieldRef()[patchi] =
            sigmaDt_.boundaryField()[patchi]
           *(psiN.boundaryField()[patchi] - psiNm1.boundaryField()[patchi]);
    }

    eqn -= damping_;
}


void Foam::fv::pcweSponge::addSup
(
    const volScalarField& rho,
    fvMatrix<scalar>& eqn,
    const label fieldI
)
{
    addSup(eqn, fieldI);
}


// ************************************************************************* //
