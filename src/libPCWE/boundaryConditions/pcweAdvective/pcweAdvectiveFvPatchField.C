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

#include "pcweAdvectiveFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::pcweAdvectiveFvPatchField<Type>::pcweAdvectiveFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    advectiveFvPatchField<Type>(p, iF),
    c0_(0),
    UName_(word::null)
{}


template<class Type>
Foam::pcweAdvectiveFvPatchField<Type>::pcweAdvectiveFvPatchField
(
    const pcweAdvectiveFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    advectiveFvPatchField<Type>(ptf, p, iF, mapper),
    c0_(ptf.c0_),
    UName_(ptf.UName_)
{}


template<class Type>
Foam::pcweAdvectiveFvPatchField<Type>::pcweAdvectiveFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    advectiveFvPatchField<Type>(p, iF, dict),
    c0_(dict.get<scalar>("c0")),
    UName_(dict.getOrDefault<word>("U", word::null))
{}


template<class Type>
Foam::pcweAdvectiveFvPatchField<Type>::pcweAdvectiveFvPatchField
(
    const pcweAdvectiveFvPatchField<Type>& ptf
)
:
    advectiveFvPatchField<Type>(ptf),
    c0_(ptf.c0_),
    UName_(ptf.UName_)
{}


template<class Type>
Foam::pcweAdvectiveFvPatchField<Type>::pcweAdvectiveFvPatchField
(
    const pcweAdvectiveFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    advectiveFvPatchField<Type>(ptf, iF),
    c0_(ptf.c0_),
    UName_(ptf.UName_)
{}


// * * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::scalarField>
Foam::pcweAdvectiveFvPatchField<Type>::advectionSpeed() const
{
    const fvPatch& p = this->patch();

    scalarField w(this->size(), c0_);

    if (!UName_.empty())
    {
        const auto* UPtr =
            this->db().template findObject<volVectorField>(UName_);

        if (UPtr)
        {
            // Face normal velocity of the mean flow
            const vectorField& Up = UPtr->boundaryField()[p.index()];
            const scalarField Un(Up & p.nf());

            w += Un;
        }
        else
        {
            WarningInFunction
                << "Mean velocity field " << UName_
                << " not found in registry;"
                << " using u_n = 0 (Sommerfeld condition)"
                << endl;
        }
    }

    // advectiveFvPatchField clips at max(w, 0) internally,
    // i.e. only outgoing waves are absorbed
    return tmp<scalarField>::New(std::move(w));
}


template<class Type>
void Foam::pcweAdvectiveFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);
    os.writeEntry("c0", c0_);
    if (!UName_.empty())
    {
        os.writeEntry("U", UName_);
    }
    fvPatchField<Type>::writeValueEntry(os);
}


// ************************************************************************* //
