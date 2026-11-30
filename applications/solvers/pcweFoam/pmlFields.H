// ---------------------------------------------------------------------
// Optional split-field PML (PCWE_DEV.md section 14)
//
//   psi = psiX + psiY + psiZ
//   (d2/dt2 + sigma_i d/dt) psi_i = c0^2 d2(psi)/dx_i^2
//
// sigma_i ramps from 0 at (layer inner edge) to sigmaMax at the outer
// boundary; a direction is only activated when the domain is longer than
// twice the layer thickness (so 1D / thin slabs do not get a spurious
// sigma in the transverse directions).
// ---------------------------------------------------------------------
const dictionary& pmlDict = pcweProperties.subOrEmptyDict("pml");
const bool usePML(pmlDict.getOrDefault<bool>("active", false));

autoPtr<volScalarField> psiaXPsl;
autoPtr<volScalarField> psiaYPsl;
autoPtr<volScalarField> psiaZPsl;
autoPtr<volScalarField> psiaXOldPsl;
autoPtr<volScalarField> psiaYOldPsl;
autoPtr<volScalarField> psiaZOldPsl;
autoPtr<volScalarField> sigmaXPsl;
autoPtr<volScalarField> sigmaYPsl;
autoPtr<volScalarField> sigmaZPsl;
autoPtr<volTensorField> diagXPsl;
autoPtr<volTensorField> diagYPsl;
autoPtr<volTensorField> diagZPsl;

if (usePML)
{
    const scalar pmlL(pmlDict.get<scalar>("thickness"));
    const scalar pmlSmax(pmlDict.get<scalar>("sigmaMax"));
    const word pmlProfile(pmlDict.getOrDefault<word>("profile", "quadratic"));

    const label nExp(pmlProfile == "linear" ? 1 : (pmlProfile == "cubic" ? 3 : 2));

    Info<< "PML: thickness " << pmlL << " m, sigmaMax " << pmlSmax
        << " 1/s, profile " << pmlProfile << endl;

    // component fields
    auto makeComponent = [&](const word& name)
    {
        return autoPtr<volScalarField>::New
        (
            IOobject(name, runTime.timeName(), mesh, IOobject::NO_READ,
                     IOobject::NO_WRITE, true),
            mesh,
            dimensionedScalar(name, dimArea/dimTime, Zero)
        );
    };

    psiaXPsl = makeComponent("psiaX");
    psiaYPsl = makeComponent("psiaY");
    psiaZPsl = makeComponent("psiaZ");
    psiaXOldPsl = makeComponent("psiaXOld");
    psiaYOldPsl = makeComponent("psiaYOld");
    psiaZOldPsl = makeComponent("psiaZOld");

    // sigma fields from the mesh bounding box
    auto makeSigma = [&](const word& name, const direction cmpt)
    {
        autoPtr<volScalarField> sPtr
        (
            new volScalarField
            (
                IOobject(name, runTime.timeName(), mesh, IOobject::NO_READ,
                         IOobject::NO_WRITE, false),
                mesh,
                dimensionedScalar(name, dimless/dimTime, Zero)
            )
        );

        const boundBox& bb = mesh.bounds();
        const scalar lo(bb.min()[cmpt]);
        const scalar hi(bb.max()[cmpt]);

        if ((hi - lo) > 2.0*pmlL)
        {
            const vectorField& Cc = mesh.C();
            scalarField& s = sPtr().primitiveFieldRef();

            forAll(Cc, i)
            {
                const scalar d = min(Cc[i][cmpt] - lo, hi - Cc[i][cmpt]);

                if (d < pmlL)
                {
                    s[i] = pmlSmax*Foam::pow((pmlL - d)/pmlL, nExp);
                }
            }
        }

        return sPtr;
    };

    sigmaXPsl = makeSigma("sigmaX", vector::X);
    sigmaYPsl = makeSigma("sigmaY", vector::Y);
    sigmaZPsl = makeSigma("sigmaZ", vector::Z);

    label nLayerCells = 0;
    for (const scalar s : sigmaXPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }
    for (const scalar s : sigmaYPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }
    for (const scalar s : sigmaZPsl().primitiveField())
    {
        if (s > 0) ++nLayerCells;
    }

    Info<< "PML: max sigma = (" << gMax(sigmaXPsl()) << ", "
        << gMax(sigmaYPsl()) << ", " << gMax(sigmaZPsl()) << ") 1/s,"
        << " layer cells = " << nLayerCells << endl;

    auto makeDiag = [&](const word& name, const direction cmpt)
    {
        tensor T(Zero);
        T(cmpt, cmpt) = 1;

        return autoPtr<volTensorField>::New
        (
            IOobject(name, runTime.timeName(), mesh, IOobject::NO_READ,
                     IOobject::NO_WRITE, true),
            mesh,
            dimensionedTensor(name, dimless, T)
        );
    };

    diagXPsl = makeDiag("diagX", vector::X);
    diagYPsl = makeDiag("diagY", vector::Y);
    diagZPsl = makeDiag("diagZ", vector::Z);

    // Initialise components so that their sum matches psia, with zero
    // initial time derivative (history level = current level).
    // A wave that propagates along x belongs to psiX only; the transverse
    // components must start at zero (initialising them with psia/3 would
    // leave a frozen, non-propagating part of the initial field behind).
    const dimensionedScalar zeroPsi("zeroPsi", psia.dimensions(), Zero);
    psiaXPsl() == psia;
    psiaYPsl() == zeroPsi;
    psiaZPsl() == zeroPsi;
    psiaXOldPsl() == psiaXPsl();
    psiaYOldPsl() == psiaYPsl();
    psiaZOldPsl() == psiaZPsl();
}
