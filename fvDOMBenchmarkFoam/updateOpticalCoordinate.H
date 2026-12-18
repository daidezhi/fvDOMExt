{
    const vectorField& C(mesh.C());

    forAll(tau, celli)
    {
        if (isParallelPlates)
        {
            scalar xi = (C[celli] - plateOrigin) & plateNormal;

            // Clamp only for round-off at the two end planes.
            xi = min(max(xi, scalar(0)), plateSeparation);
            tau[celli] = kappa * xi;
        }
        else
        {
            tau[celli] = kappa * mag(C[celli] - benchmarkCentre);
        }
    }

    volScalarField::Boundary& tauBf(tau.boundaryFieldRef());
    const surfaceVectorField::Boundary& CfBf(mesh.Cf().boundaryField());

    forAll(tauBf, patchi)
    {
        scalarField& tauF(tauBf[patchi]);
        const vectorField& Cf(CfBf[patchi]);

        forAll(tauF, facei)
        {
            if (isParallelPlates)
            {
                scalar xi = (Cf[facei] - plateOrigin) & plateNormal;
                xi = min(max(xi, scalar(0)), plateSeparation);
                tauF[facei] = kappa * xi;
            }
            else
            {
                tauF[facei] = kappa * mag(Cf[facei] - benchmarkCentre);
            }
        }
    }
}
