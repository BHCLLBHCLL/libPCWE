/*---------------------------------------------------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM        |
|  \\    /   O peration     |                                                 |
|   \\  /    A nd           | www.openfoam.com                                |
|    \\/     M anipulation  |                                                 |
-------------------------------------------------------------------------------
License
    This file is part of libPCWE (GPL-3.0-or-later).

\*---------------------------------------------------------------------------*/

#include "pcweImpedanceFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"

namespace Foam
{

pcweImpedanceFvPatchScalarField::pcweImpedanceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    advectiveFvPatchField<scalar>(p, iF),
    rho0_(1.206),
    Z_(GREAT)
{}


pcweImpedanceFvPatchScalarField::pcweImpedanceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    advectiveFvPatchField<scalar>(p, iF, dict),
    rho0_(dict.getOrDefault<scalar>("rho0", 1.206)),
    Z_(dict.get<scalar>("impedance"))
{
    if (Z_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "pcweImpedance: impedance must be positive, got " << Z_
            << exit(FatalIOError);
    }
}


pcweImpedanceFvPatchScalarField::pcweImpedanceFvPatchScalarField
(
    const pcweImpedanceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    advectiveFvPatchField<scalar>(ptf, p, iF, mapper),
    rho0_(ptf.rho0_),
    Z_(ptf.Z_)
{}


pcweImpedanceFvPatchScalarField::pcweImpedanceFvPatchScalarField
(
    const pcweImpedanceFvPatchScalarField& ptf
)
:
    advectiveFvPatchField<scalar>(ptf),
    rho0_(ptf.rho0_),
    Z_(ptf.Z_)
{}


pcweImpedanceFvPatchScalarField::pcweImpedanceFvPatchScalarField
(
    const pcweImpedanceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    advectiveFvPatchField<scalar>(ptf, iF),
    rho0_(ptf.rho0_),
    Z_(ptf.Z_)
{}


tmp<scalarField> pcweImpedanceFvPatchScalarField::advectionSpeed() const
{
    return tmp<scalarField>::New(this->size(), Z_/rho0_);
}


void pcweImpedanceFvPatchScalarField::write(Ostream& os) const
{
    advectiveFvPatchField<scalar>::write(os);
    os.writeEntry("rho0", rho0_);
    os.writeEntry("impedance", Z_);
}

} // End namespace Foam
