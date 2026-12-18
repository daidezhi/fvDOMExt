// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
Info<< "Reading thermophysical properties\n" << endl;

autoPtr<solidThermo> pThermo(solidThermo::New(mesh));
solidThermo& thermo(pThermo());

volScalarField& T(thermo.T());

#include "createRadiationModel.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
Info<< "Reading benchmarkProperties\n" << endl;
IOdictionary benchmarkProperties
(
    IOobject
    (
        "benchmarkProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const word benchmarkType
(
    benchmarkProperties.get<word>("benchmarkType")
);

const bool isParallelPlates(benchmarkType == "parallelPlates");
const bool isConcentricSpheres(benchmarkType == "concentricSpheres");

if (!isParallelPlates && !isConcentricSpheres)
{
    FatalErrorInFunction
        << "Unknown benchmarkType '" << benchmarkType << "'." << nl
        << "    Valid values are 'parallelPlates' and 'concentricSpheres'."
        << abort(FatalError);
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Check absorption and emission coefficients of the participating medium
const dictionary& aDict
(
    radiation().absorptionEmission().dict().subDict
    (
        "constantAbsorptionEmissionCoeffs"
    )
);

const dimensioned<scalar> dimAbsorptivity
(
    aDict.get<dimensioned<scalar>>("absorptivity")
);

const dimensioned<scalar> dimEmissivity
(
    aDict.get<dimensioned<scalar>>("emissivity")
);

const scalar absorptionCoeff(dimAbsorptivity.value());
const scalar emissionCoeff(dimEmissivity.value());
const scalar& kappa(absorptionCoeff);

// Kirchhoff's law of thermal radiation requires equal absorption
// and emission coefficients for a medium in local thermodynamic equilibrium.
if (mag(emissionCoeff - absorptionCoeff) > 10.0*SMALL)
{
    FatalErrorInFunction
        << "For a participating medium in local thermodynamic equilibrium, "
        << "Kirchhoff's law requires equal absorption and emission "
        << "coefficients. absorptivity = " << absorptionCoeff
        << ", emissivity = " << emissionCoeff
        << abort(FatalError);
}

if (absorptionCoeff <= SMALL)
{
    FatalErrorInFunction
        << "A positive absorption coefficient is required. absorptivity = "
        << absorptionCoeff
        << abort(FatalError);
}

const dimensioned<scalar> sigma(Foam::constant::physicoChemical::sigma);
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Common benchmark parameters.
//  Only the parameters associated with the selected benchmarkType are used.

// Parallel-plates benchmark parameters
vector benchmarkCentre(Zero);
vector plateOrigin(Zero);
vector plateNormal(Zero);
scalar plateSeparation(0.0);
scalar wallTemperature(0.0);
scalar mediumTemperature(0.0);
scalar wallEmissivity(0.0);
scalar plateFluxScale(0.0);

// Concentric-spheres benchmark parameters
scalar innerRadius(0.0);
scalar outerRadius(0.0);
scalar innerTemperature(0.0);
scalar outerTemperature(0.0);
scalar innerEmissivity(0.0);
scalar outerEmissivity(0.0);
scalar psi(0.0);
scalar tau1(0.0);
scalar tau2(0.0);
scalar q1(0.0);

const dictionary& coeffs
(
    isParallelPlates
  ? benchmarkProperties.subDict("parallelPlatesCoeffs")
  : benchmarkProperties.subDict("concentricSpheresCoeffs")
);

if (isParallelPlates)
{
    plateOrigin = coeffs.get<vector>("plateOrigin");
    plateNormal = coeffs.get<vector>("plateNormal");
    plateSeparation = coeffs.get<scalar>("separation");
    wallTemperature = coeffs.get<scalar>("wallTemperature");
    mediumTemperature = coeffs.get<scalar>("mediumTemperature");
    wallEmissivity = coeffs.get<scalar>("wallEmissivity");

    const scalar normalMag(mag(plateNormal));

    if (normalMag <= SMALL)
    {
        FatalErrorInFunction
            << "plateNormal must be non-zero."
            << abort(FatalError);
    }

    plateNormal /= normalMag;

    if (plateSeparation <= SMALL)
    {
        FatalErrorInFunction
            << "separation must be positive."
            << abort(FatalError);
    }

    if (wallEmissivity <= 0.0 || wallEmissivity > 1.0)
    {
        FatalErrorInFunction
            << "wallEmissivity must satisfy 0 < epsilon <= 1."
            << abort(FatalError);
    }

    plateFluxScale =
        sigma.value()
      * (Foam::pow4(wallTemperature) - Foam::pow4(mediumTemperature));

    if (mag(plateFluxScale) <= SMALL)
    {
        FatalErrorInFunction
            << "The parallel-plate normalization requires Tw != Tm."
            << abort(FatalError);
    }

    // The participating medium is isothermal in the parallel-plate benchmark.
    T.primitiveFieldRef() = mediumTemperature;
    T.correctBoundaryConditions();

    Info<< "Selected benchmark: parallel isothermal plates" << nl
        << "    plateNormal       = " << plateNormal << nl
        << "    separation        = " << plateSeparation << " [m]" << nl
        << "    kappa             = " << kappa << " [1/m]" << nl
        << "    tau_L             = " << kappa*plateSeparation << nl
        << "    wallTemperature   = " << wallTemperature << " [K]" << nl
        << "    mediumTemperature = " << mediumTemperature << " [K]" << nl
        << "    wallEmissivity    = " << wallEmissivity << nl
        << endl;
}
else
{
    benchmarkCentre = coeffs.getOrDefault<vector>("centre", Zero);
    innerRadius = coeffs.get<scalar>("innerRadius");
    outerRadius = coeffs.get<scalar>("outerRadius");
    innerTemperature = coeffs.get<scalar>("innerTemperature");
    outerTemperature = coeffs.get<scalar>("outerTemperature");
    innerEmissivity = coeffs.get<scalar>("innerEmissivity");
    outerEmissivity = coeffs.get<scalar>("outerEmissivity");

    if
    (
        innerRadius <= SMALL
     || outerRadius <= innerRadius
    )
    {
        FatalErrorInFunction
            << "Require 0 < innerRadius < outerRadius."
            << abort(FatalError);
    }

    tau1 = kappa * innerRadius;
    tau2 = kappa * outerRadius;

    psi = ViskantaPsi::calcPsi(tau1, tau2);

    const scalar Eb1(sigma.value() * Foam::pow4(innerTemperature));
    const scalar Eb2(sigma.value() * Foam::pow4(outerTemperature));

    q1 =
        (Eb1 - Eb2) * psi
      /
        (
            1.0
          +
            (
                (1.0/innerEmissivity - 1.0)
              + (1.0/outerEmissivity - 1.0) * Foam::sqr(tau1/tau2)
            )
          * psi
        );

    Info<< "Selected benchmark: concentric isothermal spheres" << nl
        << "    centre      = " << benchmarkCentre << nl
        << "    innerRadius = " << innerRadius << " [m]" << nl
        << "    outerRadius = " << outerRadius << " [m]" << nl
        << "    kappa       = " << kappa << " [1/m]" << nl
        << "    tau1        = " << tau1 << nl
        << "    tau2        = " << tau2 << nl
        << "    psi         = " << psi << nl
        << "    q1          = " << q1 << " [W/m2]" << nl
        << endl;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
Info<< "Creating field qrMedium\n" << endl;
volVectorField qrMedium
(
    IOobject
    (
        "qrMedium",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<vector>(dimensionSet(1,0,-3,0,0,0,0), Zero)
);

Info<< "Creating field qrDag\n" << endl;
volScalarField qrDag
(
    IOobject
    (
        "qrDag",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field qrDagExt\n" << endl;
volScalarField qrDagExt
(
    IOobject
    (
        "qrDagExt",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field qrDivDag\n" << endl;
volScalarField qrDivDag
(
    IOobject
    (
        "qrDivDag",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field qrDivDagExt\n" << endl;
volScalarField qrDivDagExt
(
    IOobject
    (
        "qrDivDagExt",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field qrDagError\n" << endl;
volScalarField qrDagError
(
    IOobject
    (
        "qrDagError",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field qrDivDagError\n" << endl;
volScalarField qrDivDagError
(
    IOobject
    (
        "qrDivDagError",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

Info<< "Creating field tau\n" << endl;
volScalarField tau
(
    IOobject
    (
        "tau",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensioned<scalar>(dimless, Zero)
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //