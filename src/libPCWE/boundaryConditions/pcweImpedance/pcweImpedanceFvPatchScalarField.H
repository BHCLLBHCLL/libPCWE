/*---------------------------------------------------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | libPCWE: PCWE aeroacoustics for OpenFOAM        |
|  \\    /   O peration     |                                                 |
|   \\  /    A nd           | www.openfoam.com                                |
|    \\/     M anipulation  |                                                 |
-------------------------------------------------------------------------------
License
    This file is part of libPCWE (GPL-3.0-or-later).

Class
    Foam::pcweImpedanceFvPatchScalarField

Description
    Locally reacting resistive impedance for the PCWE potential, implemented
    as the implicit characteristic (mixed) condition of
    advectiveFvPatchField with the effective wave speed

        w = Z / rho0

    so that the reflection coefficient is the physical one

        r = (Z - rho0 c0) / (Z + rho0 c0)

    (w = c0 reproduces the non-reflecting pcweAdvective condition, large Z
    tends to a hard wall, Z -> 0 to a pressure-release surface).

Usage
    {
        type        pcweImpedance;
        rho0        1.206;
        impedance   413.7;     // specific acoustic resistance [kg m^-2 s^-1]
        value       uniform 0;
    }

SourceFiles
    pcweImpedanceFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef pcweImpedanceFvPatchScalarField_H
#define pcweImpedanceFvPatchScalarField_H

#include "advectiveFvPatchField.H"

namespace Foam
{

class pcweImpedanceFvPatchScalarField
:
    public advectiveFvPatchField<scalar>
{
    // Private data

        scalar rho0_;
        scalar Z_;


public:

    //- Runtime type information
    TypeName("pcweImpedance");


    // Constructors

        pcweImpedanceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        pcweImpedanceFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        pcweImpedanceFvPatchScalarField
        (
            const pcweImpedanceFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        pcweImpedanceFvPatchScalarField
        (
            const pcweImpedanceFvPatchScalarField&
        );

        pcweImpedanceFvPatchScalarField
        (
            const pcweImpedanceFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

    //- Destructor
    virtual ~pcweImpedanceFvPatchScalarField() = default;


    // Member Functions

        //- Effective advection speed Z/rho0
        virtual tmp<scalarField> advectionSpeed() const;

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
