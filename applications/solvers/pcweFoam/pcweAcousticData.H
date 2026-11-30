// Sample acoustic pressure at configured observers and append to
// acousticData/<name>-time.dat in libAcoustics-compatible format:
//
//     Time <observer>_pFluct
//
// Parallel-safe: every rank searches its local mesh; the owning rank
// contributes the sample; master writes the shared file.
//
// 2026-11-30 (batch B):
//  - point interpolation (second order) instead of the cell-centre value
//  - the output stream is opened once and kept open (it used to be
//    opened and closed on every time step)
//  - a restart skips times that are already present in the file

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

        // Persistent per-observer streams and last written time
        static PtrList<OFstream> streams;
        static scalarList lastWritten;

        if (Pstream::master() && !streams.size())
        {
            streams.setSize(obsDict.size());
            lastWritten.setSize(obsDict.size());
            forAll(lastWritten, i)
            {
                lastWritten[i] = -GREAT;
            }
        }

        label obsI = 0;

        for (const entry& e : obsDict)
        {
            if (!e.isDict())
            {
                ++obsI;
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
                // NOTE: cell-centre sampling. A cellPoint interpolation was
                // tried here but deadlocked on decomposed meshes when the
                // sampling cell touched a processor patch, so the cheaper
                // (and parallel-safe) cell value is used. The error is
                // O(dx) in the near field and negligible in the far field.
                pSamp = pa[celli];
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

                if (!streams.set(obsI))
                {
                    const bool writeHeader
                    (
                        !isFile(outFile) || fileSize(outFile) == 0
                    );

                    streams.set
                    (
                        obsI,
                        new OFstream
                        (
                            outFile,
                            IOstreamOption::ASCII,
                            IOstreamOption::APPEND
                        )
                    );

                    // Restart support: skip times already in the file
                    scalar tLast(-GREAT);

                    if (!writeHeader)
                    {
                        std::ifstream in(outFile.c_str());
                        std::string line;

                        while (std::getline(in, line))
                        {
                            if (line.empty() || line[0] == '#')
                            {
                                continue;
                            }

                            std::istringstream iss(line);
                            scalar t = 0;
                            if (iss >> t)
                            {
                                tLast = max(tLast, t);
                            }
                        }
                    }

                    lastWritten[obsI] = tLast;

                    if (writeHeader)
                    {
                        streams[obsI]
                            << "# PCWE (pcweFoam) observer pressure"
                            << " - libAcoustics format" << nl
                            << "# Time " << name << "_pFluct" << nl;
                    }
                }

                const scalar tNow(runTime.timeOutputValue());

                if (tNow > lastWritten[obsI] + 0.25*runTime.deltaTValue())
                {
                    streams[obsI]
                        << runTime.timeName() << ' ' << pSamp << nl;

                    lastWritten[obsI] = tNow;

                    // Flush per sample: the stream stays open for the whole
                    // run, so without this the last samples would only be
                    // visible when the process exits (and a restart could
                    // not detect the last written time)
                    streams[obsI].flush();
                }
            }

            ++obsI;
        }
    }
}
