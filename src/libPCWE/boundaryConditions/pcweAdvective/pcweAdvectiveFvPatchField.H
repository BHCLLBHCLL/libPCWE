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
    Foam::pcweAdvectiveFvPatchField

Group
    grpOutletBoundaryConditions

Description
    Non-reflecting (absorbing) boundary condition for the PCWE acoustic
    scalar potential field \f$\psi^a\f$.

    The outgoing characteristic of the convective wave equation yields
    (see PCWE_DEV.md, eq. 4.8)

        \f[
            \frac{\partial \psi}{\partial n}
            = -\frac{1}{c_0 + u_n} \frac{\partial \psi}{\partial t}
        \f]

    which is the advection condition \f$D\psi/Dt = 0\f$ with the wave
    speed \f$w = c_0 + u_n\f$ evaluated face-by-face from the local mean
    flow normal velocity.  This generalises the built-in
    acousticWaveTransmissive condition (single constant advectiveSpeed)
    to locally varying wave speeds.

    Only outgoing waves are absorbed: the advection speed is clipped at
    zero (handled by the underlying advectiveFvPatchField).

Usage
    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        // Mandatory entries (unmodifiable)
        type                pcweAdvective;
        c0                  343.5;

        // Optional entries
        U                   Ubar;   // name of mean-velocity field [m/s]

        // Mandatory/Optional (inherited) entries
        value               uniform 0;
    }
    \endverbatim

    where the entries mean:
    \table
      Property | Description                          | Type    | Reqd | Dflt
      type     | Type name: pcweAdvective             | word    | yes  | -
      c0       | Ambient speed of sound [m/s]         | scalar  | yes  | -
      U        | Name of mean velocity field           | word    | no   | none
    \endtable

    If \c U is not found in the registry (or not specified), \f$u_n = 0\f$
    and the condition reduces to the classical Sommerfeld condition
    \f$\partial\psi/\partial n = -(1/c_0)\partial\psi/\partial t\f$.

SourceFiles
    pcweAdvectiveFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef pcweAdvectiveFvPatchField_H
#define pcweAdvectiveFvPatchField_H

#include "advectiveFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class pcweAdvectiveFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class pcweAdvectiveFvPatchField
:
    public advectiveFvPatchField<Type>
{
    // Private Data

        //- Ambient speed of sound [m/s]
        scalar c0_;

        //- Name of the mean-velocity field (empty -> u_n = 0)
        word UName_;


public:

    //- Runtime type information
    TypeName("pcweAdvective");


    // Constructors

        //- Construct from patch and internal field
        pcweAdvectiveFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        pcweAdvectiveFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given pcweAdvectiveFvPatchField
        //- onto a new patch
        pcweAdvectiveFvPatchField
        (
            const pcweAdvectiveFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        pcweAdvectiveFvPatchField
        (
            const pcweAdvectiveFvPatchField&
        );

        //- Construct as copy setting internal field reference
        pcweAdvectiveFvPatchField
        (
            const pcweAdvectiveFvPatchField&,
            const DimensionedField<Type, volMesh>&
        );


    // Member Functions

        // Evaluation

            //- Advection speed at the boundary: c0 + u_n (face by face)
            virtual tmp<scalarField> advectionSpeed() const;


        // IO

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "pcweAdvectiveFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
