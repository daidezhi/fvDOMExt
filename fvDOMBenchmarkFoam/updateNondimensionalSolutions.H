{
    Info<< "Updating nondimensional solutions\n" << endl;

    const vectorField& C(mesh.C());
    const surfaceVectorField::Boundary& CfBf(mesh.Cf().boundaryField());

    scalar plateDenominator(1.0);
    scalar plateTauL(0.0);

    if (isParallelPlates)
    {
        plateTauL = kappa * plateSeparation;

        plateDenominator +=
            (1.0/wallEmissivity - 1.0)
          * (1.0 - 2.0*ViskantaPsi::detail::En(3, plateTauL));
    }


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    // Dimensionless Heat Flux: qrDag & qrDagExt

    forAll(qrDag, celli)
    {
        if (isParallelPlates)
        {
            const scalar tauI(tau[celli]);

            qrDag[celli] = (qrMedium[celli] & plateNormal) / plateFluxScale;

            qrDagExt[celli] =
                2.0
              * (
                    ViskantaPsi::detail::En(3, tauI)
                  - ViskantaPsi::detail::En(3, plateTauL - tauI)
                )
              / plateDenominator;
        }
        else
        {
            const vector rVec(C[celli] - benchmarkCentre);
            const scalar rMag(mag(rVec));
            const vector eR(rVec/max(rMag, VSMALL));

            qrDag[celli] = (qrMedium[celli] & eR) / q1;

            qrDagExt[celli] = Foam::sqr(tau1 / tau[celli]);
        }
    }

    // Update boundary fields
    volScalarField::Boundary& qrDagBf(qrDag.boundaryFieldRef());
    volScalarField::Boundary& qrDagExtBf(qrDagExt.boundaryFieldRef());
    const volScalarField::Boundary& tauBf(tau.boundaryField());
    const volVectorField::Boundary& qrMediumBf(qrMedium.boundaryField());

    forAll(qrDagBf, patchi)
    {
        scalarField& qrDagF(qrDagBf[patchi]);
        scalarField& qrDagExtF(qrDagExtBf[patchi]);
        const scalarField& tauF(tauBf[patchi]);
        const vectorField& Cf(CfBf[patchi]);
        const vectorField& qrMediumF(qrMediumBf[patchi]);

        forAll(qrDagF, facei)
        {
            if (isParallelPlates)
            {
                qrDagF[facei] = (qrMediumF[facei] & plateNormal) / plateFluxScale;

                qrDagExtF[facei] =
                    2.0
                  * (
                        ViskantaPsi::detail::En(3, tauF[facei])
                      - ViskantaPsi::detail::En(3, plateTauL - tauF[facei])
                    )
                  / plateDenominator;
            }
            else
            {
                const vector rVec(Cf[facei] - benchmarkCentre);
                const scalar rMag(mag(rVec));
                const vector eR(rVec/max(rMag, VSMALL));

                qrDagF[facei] = (qrMediumF[facei] & eR) / q1;

                qrDagExtF[facei] = Foam::sqr(tau1 / tauF[facei]);
            }
        }
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    // Dimensionless Heat Flux Gradient: qrDivDag & qrDivDagExt
    tmp<volVectorField> tQrDagGrad(fvc::grad(qrDag, "leastSquares"));
    const volVectorField& qrDagGrad(tQrDagGrad());

    forAll(qrDivDag, celli)
    {
        if (isParallelPlates)
        {
            const scalar tauI(tau[celli]);

            qrDivDag[celli] = (qrDagGrad[celli] & plateNormal) / kappa;

            qrDivDagExt[celli] =
                -2.0
              * (
                    ViskantaPsi::detail::En(2, tauI)
                  + ViskantaPsi::detail::En(2, plateTauL - tauI)
                )
              / plateDenominator;
        }
        else
        {
            const vector rVec(C[celli] - benchmarkCentre);
            const scalar rMag(mag(rVec));
            const vector eR(rVec/max(rMag, VSMALL));

            qrDivDag[celli] = (qrDagGrad[celli] & eR) / kappa;

            qrDivDagExt[celli] = -2.0*Foam::sqr(tau1) / Foam::pow3(tau[celli]);
        }
    }

    volScalarField::Boundary& qrDivDagBf(qrDivDag.boundaryFieldRef());
    volScalarField::Boundary& qrDivDagExtBf(qrDivDagExt.boundaryFieldRef());
    const volVectorField::Boundary& qrDagGradBf(qrDagGrad.boundaryField());

    forAll(qrDivDagBf, patchi)
    {
        scalarField& qrDivDagF(qrDivDagBf[patchi]);
        scalarField& qrDivDagExtF(qrDivDagExtBf[patchi]);
        const scalarField& tauF(tauBf[patchi]);
        const vectorField& Cf(CfBf[patchi]);
        const vectorField& gradF(qrDagGradBf[patchi]);

        forAll(qrDivDagF, facei)
        {
            if (isParallelPlates)
            {
                qrDivDagF[facei] = (gradF[facei] & plateNormal) / kappa;

                qrDivDagExtF[facei] =
                    -2.0
                  * (
                        ViskantaPsi::detail::En(2, tauF[facei])
                      + ViskantaPsi::detail::En(2, plateTauL - tauF[facei])
                    )
                  / plateDenominator;
            }
            else
            {
                const vector rVec(Cf[facei] - benchmarkCentre);
                const scalar rMag(mag(rVec));
                const vector eR(rVec/max(rMag, VSMALL));

                qrDivDagF[facei] = (gradF[facei] & eR) / kappa;

                qrDivDagExtF[facei] =
                    -2.0 * Foam::sqr(tau1) / Foam::pow3(tauF[facei]);
            }
        }
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
}
