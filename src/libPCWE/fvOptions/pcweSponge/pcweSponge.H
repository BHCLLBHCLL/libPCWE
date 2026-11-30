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
    Foam::fv::pcweSponge

Group
    grpFvOptionsSources

Description
    Sponge (absorbing) layer for the PCWE acoustic scalar potential
    \f$\psi^a\f$ equation.

    Adds a volume damping term

        \f[
            \sigma(\boldsymbol{x}) \frac{\partial \psi}{\partial t}
        \f]

    to the wave equation inside the selected cell set, with a smooth
    ramp of \f$\sigma\f$ from zero to \f$\sigma_{max}\f$.  Combined with the
    pcweAdvective non-reflecting boundary condition this suppresses
    outgoing-wave reflections from truncated computational domains
    (PCWE_DEV.md, eq. 4.9).

    The damping is applied semi-implicitly as
    \f$ \sigma(\psi - \psi^{old})/\Delta t \f$ (first-order-in-time
    approximation of \f$\sigma\,\partial\psi/\partial t\f$), which is
    stable for arbitrary \f$\sigma\Delta t\f$.

    Two ramp geometries are supported:
    - radial  : distance from a point (origin, radius1, radius2)
    - normal  : distance from a patch plane, measured along the
                patch-face normal direction (patch, thickness)

Sources applied to:
    \verbatim
      psia | Acoustic scalar potential [m^2/s]
    \endverbatim

Usage
    Minimal example by using \c constant/fvOptions:
    \verbatim
    sponge
    {
        type            pcweSponge;
        selectionMode   all;          // typically the whole domain

        // Mandatory entries
        geometry        radial;       // radial | normal
        sigmaMax        200;          // [1/s]

        // radial geometry entries
        origin          (0 0 0);
        radius1         0.8;
        radius2         1.5;

        // normal geometry entries (instead of radial)
        // patch           outlet;
        // thickness      0.5;

        // Optional entries
        profile         quadratic;    // linear | quadratic | exponential
        nRamp           2;            // exponent for power profiles

        // Mandatory/Optional (inherited) entries
        active          yes;
        fields          (psia);
    }
    \endverbatim

SourceFiles
    pcweSponge.C

\*---------------------------------------------------------------------------*/

#ifndef pcweSponge_H
#define pcweSponge_H

#include "cellSetOption.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

/*---------------------------------------------------------------------------*\
                        Class pcweSponge Declaration
\*---------------------------------------------------------------------------*/

class pcweSponge
:
    public fv::cellSetOption
{
    // Private Data

        //- Ramp factor field (0 <= ramp <= 1) [-]
        volScalarField ramp_;

        //- Maximum damping coefficient [1/s]
        scalar sigmaMax_;

        //- Ramp geometry type
        enum rampGeometry
        {
            RADIAL,
            NORMAL
        };

        //- Selected geometry
        rampGeometry geometry_;

        //- Sphere centre location (radial geometry)
        point x0_;

        //- Inner radius (radial geometry)
        scalar r1_;

        //- Outer radius (radial geometry)
        scalar r2_;

        //- Patch name (normal geometry)
        word patchName_;

        //- Layer thickness (normal geometry)
        scalar thickness_;

        //- Layer exponent for power-law profiles
        scalar nRamp_;

        //- Profile type name
        word profile_;

        //- Time index at which the ramp was last rebuilt (moving meshes)
        label rampTimeIndex_;

        //- Cached sigma/deltaT field [1/s^2]
        volScalarField sigmaDt_;

        //- Cached damping term -sigma (psi^n - psi^(n-1))/dt [m^2/s^3]
        volScalarField damping_;

        //- 1/deltaT for which sigmaDt_ was built
        scalar sigmaDtCached_;


protected:

    // Protected Member Functions

        //- Compute the ramp factor field
        void setRamp();


public:

    //- Runtime type information
    TypeName("pcweSponge");


    // Constructors

        //- Construct from dictionary
        pcweSponge
        (
            const word& name,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        pcweSponge(const pcweSponge&) = delete;

        //- No copy assignment
        void operator=(const pcweSponge&) = delete;


    //- Destructor
    virtual ~pcweSponge() = default;


    // Member Functions

        //- Read dictionary
        virtual bool read(const dictionary& dict);

        //- Add damping term to the psi-equation
        virtual void addSup
        (
            fvMatrix<scalar>& eqn,
            const label fieldI
        );

        //- Add damping term (compressible signature, unused)
        virtual void addSup
        (
            const volScalarField& rho,
            fvMatrix<scalar>& eqn,
            const label fieldI
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
