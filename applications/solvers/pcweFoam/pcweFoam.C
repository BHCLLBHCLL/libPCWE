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

Application
    pcweFoam

Group
    grpAcousticSolvers

Description
    Perturbed Convective Wave Equation (PCWE) aeroacoustics solver.

    Solves the second-order wave equation for the acoustic scalar
    potential psi^a driven by incompressible flow pressure sources
    (PCWE_DEV.md, eq. 1.2/1.4):

        \f[
            \frac{1}{c_0^2}\frac{D^2 \psi^a}{D t^2}
          - \nabla \cdot \nabla \psi^a
          = -\frac{1}{\rho_0 c_0^2}\frac{D p^{ic}}{D t}
        \f]

    with derived quantities

        \f[
            p^a = \rho_0 \frac{D \psi^a}{D t}, \qquad
            \boldsymbol{u}^a = -\nabla \psi^a, \qquad
            \rho^a = \frac{p^a}{c_0^2}
        \f]

    Milestone M1 scope (static medium, no mean-flow convection):
    leapfrog time stepping (fvm::d2dt2 + explicit Laplacian),
    analytic / preset source terms, pcweAdvective absorbing boundary
    condition and pcweSponge fvOption.

    \vartable
        c0      | Ambient speed of sound [m/s]
        rho0    | Ambient density [kg/m^3]
        psia    | Acoustic scalar potential [m^2/s]
        pa      | Acoustic pressure [Pa]
    \endvartable

SourceFiles
    pcweFoam.C

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fvOptions.H"
#include "pcweTimeInterpolation.H"
#include "interpolationCellPoint.H"

#include <fstream>
#include <sstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Perturbed Convective Wave Equation (PCWE) aeroacoustics solver."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"

    #include "createFields.H"      // pcweProperties + psia/pa/source (self-contained:
                                   // postProcess.H includes it before this point)

    Info<< "\nStarting PCWE time loop\n" << endl;

    while (runTime.run())
    {
        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "acousticCourantNo.H"
        #include "setAcousticDeltaT.H"

        if (runTime.timeIndex() == 1)
        {
            // Exact leapfrog start for zero initial time derivative:
            // after the old-time promotion psi^0 is in place, assign the
            // Taylor-corrected ghost level
            //   psi^(-1) = psi^0 + 0.5*deltaT^2*c0^2*laplacian(psi^0)
            // so that the first leapfrog step equals the 2nd-order
            // Taylor step (PCWE_DEV.md, section 4.3 startup handling).
            volScalarField& psi0 = psia.oldTime();
            volScalarField& psim1 = psia.oldTime().oldTime();

            psim1 ==
                psi0 + 0.5*sqr(runTime.deltaT())*sqr(c0)*fvc::laplacian(psi0);
        }

        #include "psiaEqn.H"

        // Acoustic pressure p^a = rho0 * D(psi^a)/Dt  (eq. 1.3)
        if (runTime.timeIndex() >= 2)
        {
            // Second-order backward difference (consistent with d2dt2)
            pa =
                rho0
               *(
                    1.5*psia
                  - 2.0*psia.oldTime()
                  + 0.5*psia.oldTime().oldTime()
                )/runTime.deltaT();
        }
        else
        {
            pa = rho0*fvc::ddt(psia);
        }
        pa.correctBoundaryConditions();

        #include "pcweMonitor.H"
        #include "pcweAcousticData.H"

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
