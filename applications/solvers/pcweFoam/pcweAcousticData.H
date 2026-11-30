// Sample acoustic pressure at configured observers and append to
// acousticData/<name>-time.dat in libAcoustics-compatible format:
//
//     Time mic_noise_pFluct
//
// Parallel-safe: every rank searches its local mesh; the owning rank
// contributes the sample; master appends the shared file.  Paths are
// resolved relative to the GLOBAL (non-processor) case directory.

{
    const dictionary& obsDict = pcweProperties.subOrEmptyDict("observers");

    if (!obsDict.empty())
    {
        const fileName dataDir
        (
            pcweProperties.getOrDefault<fileName>
            (
                "acousticDataDir",
                "../acousticData"
            )
        );

        fileName absDir = dataDir;
        absDir.expand();
        if (!absDir.isAbsolute())
        {
            absDir =
                mesh.time().rootPath()
               /mesh.time().globalCaseName()
               /absDir;
        }

        if (Pstream::master())
        {
            mkDir(absDir);
        }

        for (const entry& e : obsDict)
        {
            if (!e.isDict())
            {
                continue;
            }

            const dictionary& od = e.dict();
            const word name = e.keyword();
            const point loc = od.get<point>("position");

            scalar pSamp = 0;
            label nFound = 0;

            const label celli = mesh.findCell(loc);
            if (celli >= 0)
            {
                pSamp = pa[celli];   // cell-centre sample (robust, cheap)
                nFound = 1;
            }

            reduce(nFound, sumOp<label>());
            reduce(pSamp, sumOp<scalar>());

            if (nFound > 1)
            {
                pSamp /= nFound;     // AMI/overlap edge case
            }

            if (Pstream::master())
            {
                const fileName outFile(absDir/(name + "-time.dat"));
                const bool writeHeader(!isFile(outFile));

                OFstream os
                (
                    outFile,
                    IOstreamOption::ASCII,
                    IOstreamOption::APPEND
                );

                if (writeHeader)
                {
                    os << "# PCWE (pcweFoam) observer pressure"
                       << " - libAcoustics format" << nl
                       << "# Time mic_noise_pFluct" << nl;
                }

                os << runTime.timeName() << ' ' << pSamp << ' ' << nl;
            }
        }
    }
}
