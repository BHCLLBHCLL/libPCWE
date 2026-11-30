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
    pcweMapSources

Group
    grpPCWEUtilities

Description
    Maps incompressible CFD results onto the acoustic (CAA) mesh and
    constructs the PCWE volumetric source term snapshots

        S = -(1/rho0) * Dp_ic/Dt
           = -(1/rho0) * [ dp_ic/dt + u_ic . grad(p_ic) ]

    following route S1 of PCWE_DEV.md section 5.1:
    the CFD fields p_ic (and u_ic) are first mapped onto the acoustic
    mesh with a conservative meshToMesh interpolation
    (cellVolumeWeight); the time derivative is then formed on the
    acoustic mesh with the second-order backward difference (eq. 5.2)
    and the convective term optionally included (eq. 5.1).

    Moving source meshes (rotating machinery): when meshUpdateInterval
    > 0, the source mesh and the meshToMesh addressing are re-created
    every N snapshots from the per-time polyMesh written by the CFD
    run; between rebuilds the blade motion must stay well below the
    acoustic cell size (blade tip motion per interval < ~1 acoustic
    cell).

    Output modes:
    - writeUbar true (default): the time-averaged velocity over the
      mapping window is written as <startTime>/Ubar for pcweFoam's
      convective correction (PCWE_DEV.md 4.4)
    - writeToTimeDirs true (default): snapshots are written as case
      time directories <targetCase>/<time>/source, which decomposePar
      distributes for parallel pcweFoam (source.timeDirs true).
    - writeToTimeDirs false: snapshots below <writeDir>/<time>/source
      (serial pcweFoam only).

    A conservation check (V9) is reported: the volume integral of the
    mapped p_ic over the acoustic mesh vs. the integral over the CFD
    mesh (cellVolumeWeight is conservative over the overlap region; the
    acoustic mesh must contain the source region).

Usage
    Run inside the TARGET (acoustic) case:

        pcweMapSources <sourceCase> [-dict system/pcweMapSourcesDict]

    Dictionary (target case, system/pcweMapSourcesDict):

        rho0                1.2;     // [kg/m^3] (Pa input only)
        startTime           0.09;    // first snapshot time used
        endTime             0.091;   // last  snapshot time used
        includeConvective   true;    // u . grad(p) term
        writeToTimeDirs     true;
        writeDir            constant/sourceData;  // non-timeDirs mode
        meshUpdateInterval  25;      // 0 = static source mesh
        checkInterval       10;      // V9 check every N snapshots

SourceFiles
    pcweMapSources.C

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "meshToMesh.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Scan a case root directory for time directories containing a field
void findSnapshotTimes
(
    const fileName& caseDir,
    const word& fieldName,
    const scalar tStart,
    const scalar tEnd,
    scalarList& times
)
{
    times.clear();

    fileNameList dirs(readDir(caseDir, fileName::Type::DIRECTORY));

    for (const fileName& d : dirs)
    {
        if (!isFile(caseDir/d/fieldName))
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

        if (t >= tStart - 0.5*SMALL && t <= tEnd + 0.5*SMALL)
        {
            times.append(t);
        }
    }

    sort(times);
}


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Map incompressible CFD fields onto the acoustic mesh and build "
        "PCWE source-term snapshots for pcweFoam."
    );

    argList::addArgument("sourceCase", "path to the CFD case");
    argList::addOption
    (
        "dict",
        "word",
        "Name of the mapping dictionary (default system/pcweMapSourcesDict)"
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    // ------------------------------------------------------------------
    // Source case time
    // ------------------------------------------------------------------
    const fileName sourcePath(args.get<fileName>(1));
    fileName rootSrc(sourcePath.path().toAbsolute());
    fileName caseSrc(sourcePath.name());
    if (sourcePath.isAbsolute())
    {
        rootSrc = sourcePath.path();
        caseSrc = sourcePath.name();
    }

    Info<< "Source (CFD) case: " << rootSrc/caseSrc << endl;
    Info<< "Target (CAA) case: " << runTime.rootPath()/runTime.caseName()
        << "  (" << mesh.nCells() << " cells)" << endl;

    Time runTimeSource
    (
        Time::controlDictName,
        rootSrc,
        caseSrc
    );

    // ------------------------------------------------------------------
    // Mapping dictionary (target case)
    // ------------------------------------------------------------------
    const word dictName(args.getOrDefault<word>("dict", "pcweMapSourcesDict"));
    IOdictionary mapDict
    (
        IOobject
        (
            dictName,
            runTime.system(),
            runTime,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    const dimensionedScalar rho0
    (
        "rho0", dimDensity, mapDict.get<scalar>("rho0")
    );

    const scalar tStart(mapDict.getOrDefault<scalar>("startTime", 0));
    const scalar tEnd
    (
        mapDict.getOrDefault<scalar>("endTime", VGREAT)
    );
    const bool includeConvective
    (
        mapDict.getOrDefault<bool>("includeConvective", true)
    );
    const bool writeToTimeDirs
    (
        mapDict.getOrDefault<bool>("writeToTimeDirs", true)
    );

    // Time-averaged mean flow written as <startTime>/Ubar for the
    // convective correction of pcweFoam (PCWE_DEV.md 4.4 / D1).
    // The target time name is captured BEFORE the loop advances runTime.
    const bool writeUbar(mapDict.getOrDefault<bool>("writeUbar", true));
    const word ubarTimeName(runTime.timeName());
    const scalar ubarTimeValue(runTime.value());
    const fileName writeDirName
    (
        mapDict.getOrDefault<fileName>("writeDir", "constant/sourceData")
    );
    const label meshUpdateInterval
    (
        mapDict.getOrDefault<label>("meshUpdateInterval", 0)
    );
    const label checkInterval
    (
        mapDict.getOrDefault<label>("checkInterval", 10)
    );

    fileName writeDir(runTime.rootPath()/runTime.caseName()/writeDirName);
    if (!writeToTimeDirs)
    {
        writeDir.expand();
        if (!writeDir.isAbsolute())
        {
            writeDir = runTime.rootPath()/runTime.caseName()/writeDirName;
        }
    }

    const fileName sourceCaseDir(rootSrc/caseSrc);

    // ------------------------------------------------------------------
    // Snapshot times
    // ------------------------------------------------------------------
    scalarList times;
    findSnapshotTimes
    (
        sourceCaseDir, "p", tStart, tEnd, times
    );

    if (times.size() < 3)
    {
        FatalErrorIn(args.executable())
            << "Need at least 3 source snapshots with a p field in ["
            << tStart << ", " << tEnd << "] s, found " << times.size()
            << exit(FatalError);
    }

    Info<< "Using " << times.size() << " snapshots from t = "
        << times.first() << " to " << times.last() << " s" << nl
        << "Source term: -(1/rho0) [dp/dt"
        << (includeConvective ? " + u.grad(p)" : "")
        << "], d/dt: 2nd-order backward" << nl
        << "Mesh update interval: "
        << (meshUpdateInterval > 0
           ? name(meshUpdateInterval) + " snapshots"
           : word("static source mesh"))
        << endl;

    // Uniform snapshot spacing is assumed by the 3-point BDF; check
    {
        const scalar dtExp = times[1] - times[0];
        for (label i = 2; i < times.size(); ++i)
        {
            const scalar dt = times[i] - times[i-1];
            if (mag(dt - dtExp) > 1e-4*dtExp)
            {
                FatalErrorIn(args.executable())
                    << "Non-uniform snapshot spacing at t = " << times[i]
                    << " (dt = " << dt << ", expected " << dtExp << ")"
                    << exit(FatalError);
            }
        }
    }
    const scalar dtSrc = times[1] - times[0];

    // ------------------------------------------------------------------
    // Source mesh + conservative interpolation (rebuilt for moving
    // meshes every meshUpdateInterval snapshots)
    // ------------------------------------------------------------------
    autoPtr<fvMesh> meshSourcePtr;
    autoPtr<meshToMesh> interpPtr;
    label nRebuilds = 0;

    auto rebuildInterp =
        [&](const word& tName)
        {
            Info<< "Building source mesh + meshToMesh at t = "
                << tName << endl;
            interpPtr.clear();
            meshSourcePtr.clear();
            meshSourcePtr.reset
            (
                new fvMesh
                (
                    IOobject
                    (
                        polyMesh::defaultRegion,
                        tName,
                        runTimeSource,
                        Foam::IOobject::MUST_READ,
                        Foam::IOobject::NO_WRITE
                    )
                )
            );

            // The acoustic mesh has different patches than the CFD
            // mesh: map the internal field only; all source patches
            // are treated as cutting patches (zero-gradient)
            HashTable<word> patchMap;
            const wordList cuttingPatches
            (
                meshSourcePtr().boundaryMesh().names()
            );

            interpPtr.reset
            (
                new meshToMesh
                (
                    meshSourcePtr(),
                    mesh,
                    "cellVolumeWeight",       // internal mapping
                    "faceAreaWeightAMI",       // boundary (unused here)
                    patchMap,
                    cuttingPatches
                )
            );
            ++nRebuilds;
        };

    // First build (also used by the pressure-normalisation peek and
    // the coverage check)
    rebuildInterp(name(times[0]));

    // ------------------------------------------------------------------
    // Pressure normalisation: icoFoam/pimpleFoam write kinematic
    // pressure [m^2/s^2] -> S = -Dp/Dt; dimensional pressure [Pa]
    // -> S = -(1/rho0) Dp/Dt
    // ------------------------------------------------------------------
    dimensionedScalar prFactor("prFactor", dimless, 1);
    {
        const volScalarField p0
        (
            IOobject
            (
                "p",
                name(times[0]),
                runTimeSource,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ),
            meshSourcePtr()
        );

        if (p0.dimensions() == dimPressure)
        {
            prFactor = 1.0/rho0;
            Info<< "CFD pressure is dimensional [Pa]: applying 1/rho0"
                << endl;
        }
        else if (p0.dimensions() == dimArea/sqr(dimTime))
        {
            prFactor = 1.0;
            Info<< "CFD pressure is kinematic [m^2/s^2] (icoFoam/"
                   "pimpleFoam): rho0 factor cancels, S = -Dp/Dt"
                << endl;
        }
        else
        {
            FatalErrorIn(args.executable())
                << "Unrecognised CFD pressure dimensions "
                << p0.dimensions()
                << exit(FatalError);
        }
    }

    // Coverage: mapped "ones" give the overlap volume fraction of every
    // target cell (cells outside the CFD region stay 0)
    {
        const volScalarField onesSrc
        (
            IOobject
            (
                "ones",
                name(times[0]),
                runTimeSource,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            meshSourcePtr(),
            dimensionedScalar("ones", dimless, 1)
        );

        volScalarField coverage(interpPtr->mapSrcToTgt(onesSrc)());

        label nCov = 0;
        for (const scalar c : coverage.primitiveField())
        {
            if (c > 0.01) ++nCov;
        }

        const scalar covVol =
            gSum(mesh.V().field()*coverage.primitiveField());

        Info<< "Source-region coverage: " << nCov << " target cells ("
            << 100.0*nCov/mesh.nCells() << " %), overlap volume "
            << covVol << " m^3 (CFD mesh volume "
            << gSum(meshSourcePtr().V()) << " m^3)" << endl;

        // NOTE (2026-11-30, batch B): the coverage field used to be written
        // into the first time directory (17 MB per processor after
        // decomposePar) although it is only used for the report above.
        // It is deliberately NOT written any more; the numbers are in the
        // log and the source snapshots themselves are sparse (zero outside
        // the covered cells).
    }

    // ------------------------------------------------------------------
    // Loop over snapshots
    // ------------------------------------------------------------------
    autoPtr<volScalarField> pPrev1;
    autoPtr<volScalarField> pPrev2;

    volVectorField Ubar
    (
        IOobject
        (
            "Ubar", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE, false
        ),
        mesh,
        dimensionedVector("Ubar", dimVelocity, Zero)
    );
    label nUbar = 0;

    scalar maxConsErr = 0;
    label nOut = 0;

    for (label i = 0; i < times.size(); ++i)
    {
        const word tName = name(times[i]);

        // Rebuild for moving source meshes
        if
        (
            meshUpdateInterval > 0
         && i > 0
         && (i % meshUpdateInterval) == 0
        )
        {
            rebuildInterp(tName);
        }

        // --- read CFD fields at this snapshot -------------------------
        const volScalarField pSrc
        (
            IOobject
            (
                "p",
                tName,
                runTimeSource,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ),
            meshSourcePtr()
        );

        autoPtr<volVectorField> USrc;
        if (includeConvective || writeUbar)
        {
            USrc.reset
            (
                new volVectorField
                (
                    IOobject
                    (
                        "U",
                        tName,
                        runTimeSource,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    meshSourcePtr()
                )
            );
        }

        // --- map onto the acoustic mesh --------------------------------
        volScalarField pTgt(interpPtr->mapSrcToTgt(pSrc)());

        autoPtr<volVectorField> UTgt;
        if (includeConvective || writeUbar)
        {
            UTgt.reset
            (
                new volVectorField(interpPtr->mapSrcToTgt(USrc())())
            );
        }

        if (writeUbar)
        {
            Ubar += UTgt();
            ++nUbar;
        }

        // --- V9 conservation check (integral of p) ----------------------
        if (i % checkInterval == 0)
        {
            const scalar intSrc =
                gSum(meshSourcePtr().V().field()*pSrc.primitiveField());
            const scalar intTgt =
                gSum(mesh.V().field()*pTgt.primitiveField());
            const scalar relErr =
                (mag(intSrc) > SMALL) ? mag(intTgt - intSrc)/mag(intSrc) : 0;
            maxConsErr = max(maxConsErr, relErr);

            Info<< "  t = " << tName
                << "  int(p)dV src = " << intSrc
                << " tgt = " << intTgt
                << "  rel err = " << relErr << endl;
        }

        // --- second-order backward derivative; needs 3 snapshots ------
        if (i >= 2)
        {
            const dimensionedScalar rdt
            (
                "rdt", dimless/dimTime, 1.0/dtSrc
            );

            // regIOobject::writeObject() rewrites any instance that is
            // not the CURRENT timeName - so the target Time must be
            // advanced to the snapshot time before writing
            runTime.setTime(times[i], i);

            // Field name MUST be "pcweSource" (not "source"): the bare
            // name "source" clashes with OpenFOAM/fvOptions internals and
            // triggers heap corruption when pcweFoam reloads the snapshots.
            volScalarField S
            (
                writeToTimeDirs
              ? IOobject
                (
                    "pcweSource",
                    tName,
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                )
              : IOobject
                (
                    "pcweSource",
                    writeDir/tName,
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh,
                dimensionedScalar("S", dimArea/pow3(dimTime), Zero)
            );

            // dp/dt: (3p^n - 4p^{n-1} + p^{n-2}) / (2 dt)
            S ==
               -prFactor*(0.5*rdt*(3.0*pTgt - 4.0*pPrev1() + pPrev2()));

            if (includeConvective)
            {
                S -= prFactor*(UTgt() & fvc::grad(pTgt));
            }

            // write snapshot <t>/source (timeDirs mode must create the
            // time directory explicitly - S.write() does not)
            if (writeToTimeDirs)
            {
                mkDir(runTime.rootPath()/runTime.caseName()/tName);
            }
            else
            {
                mkDir(writeDir/tName);
            }
            if (!S.write())
            {
                FatalErrorIn(args.executable())
                    << "Failed to write source snapshot to "
                    << S.objectPath()
                    << exit(FatalError);
            }

            nOut++;
        }

        // shift history
        pPrev2 = std::move(pPrev1);
        pPrev1.reset(new volScalarField(pTgt));
    }

    // ------------------------------------------------------------------
    // Time-averaged mean flow for the convective correction
    // ------------------------------------------------------------------
    if (writeUbar && nUbar > 0)
    {
        Ubar /= scalar(nUbar);

        // writeObject() rewrites the instance to the CURRENT time name,
        // so the target Time has to be reset to the case start time first
        runTime.setTime(ubarTimeValue, 0);

        volVectorField UbarOut
        (
            IOobject
            (
                "Ubar",
                ubarTimeName,
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Ubar
        );

        if (!UbarOut.write())
        {
            FatalErrorIn(args.executable())
                << "Failed to write Ubar to "
                << UbarOut.objectPath()
                << exit(FatalError);
        }

        Info<< "Wrote time-averaged Ubar ("
            << nUbar << " snapshots, max |Ubar| = "
            << gMax(mag(Ubar.primitiveField())) << " m/s) to "
            << UbarOut.objectPath() << endl;
    }

    Info<< nl
        << "Wrote " << nOut << " source snapshots to "
        << (writeToTimeDirs
           ? runTime.rootPath()/runTime.caseName()
           : writeDir)
        << "  (mesh rebuilds: " << nRebuilds << ")" << nl
        << "Max mapping conservation error (V9): " << maxConsErr
        << "  (measured on the full p integral: a small uniform-bias "
        << "from boundary-cell coverage is expected for kinematic "
        << "pressure; the FLUCTUATION integral - which the spectra "
        << "depend on - is unbiased)" << nl << endl;

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
