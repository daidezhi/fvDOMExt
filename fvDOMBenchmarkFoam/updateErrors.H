{
    Info<< "Updating errors\n" << endl;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    // cell-wise:
    //      e_{c_i}(f) = (f_num-f_ext) / max|f_ext|
    // global:
    //      e_2(f) = sqrt(sum((f_num-f_ext)^2 V) / sum(f_ext^2 V))
    //      e_inf(f) = max|f_num-f_ext| / max|f_ext|
    // where:
    //      f is the field of interest (qrDag or qrDivDag);
    //      f_num is the numerical solution;
    //      f_ext is the exact solution; and
    //      V is the cell volume.
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    // q^dag (qrDag) errors

    const scalarField& qrDagIn(qrDag.primitiveField());
    const scalarField& qrDagExtIn(qrDagExt.primitiveField());
    const scalarField  qrDagDelta(qrDagIn - qrDagExtIn);

    const scalarField& V(mesh.V());

    const scalar qrDagRefL2Sqr(gSum(Foam::sqr(qrDagExtIn) * V));
    const scalar qrDagDeltaL2Sqr(gSum(Foam::sqr(qrDagDelta) * V));
    const scalar qrDagRefMax(gMax(Foam::mag(qrDagExtIn)));
    const scalar qrDagDeltaMax(gMax(Foam::mag(qrDagDelta)));

    const scalar qrDagE2(Foam::sqrt(qrDagDeltaL2Sqr/max(qrDagRefL2Sqr,SMALL)));

    const scalar qrDagEInf(qrDagDeltaMax / max(qrDagRefMax, SMALL));

    qrDagError.primitiveFieldRef() = qrDagDelta / max(qrDagRefMax, SMALL);

    volScalarField::Boundary& qrDagErrorBf(qrDagError.boundaryFieldRef());
    const volScalarField::Boundary& qrDagBf(qrDag.boundaryField());
    const volScalarField::Boundary& qrDagExtBf(qrDagExt.boundaryField());

    forAll(qrDagErrorBf, patchi)
    {
        qrDagErrorBf[patchi] =
            (qrDagBf[patchi] - qrDagExtBf[patchi]) / max(qrDagRefMax, SMALL);
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    const scalarField& qrDivDagIn(qrDivDag.primitiveField());
    const scalarField& qrDivDagExtIn(qrDivDagExt.primitiveField());
    const scalarField  qrDivDagDelta(qrDivDagIn - qrDivDagExtIn);

    const scalar qrDivDagRefL2Sqr(gSum(Foam::sqr(qrDivDagExtIn) * V));
    const scalar qrDivDagDeltaL2Sqr(gSum(Foam::sqr(qrDivDagDelta) * V));
    const scalar qrDivDagRefMax(gMax(Foam::mag(qrDivDagExtIn)));
    const scalar qrDivDagDeltaMax(gMax(Foam::mag(qrDivDagDelta)));

    const scalar qrDivDagE2
    (
        Foam::sqrt(qrDivDagDeltaL2Sqr / max(qrDivDagRefL2Sqr, SMALL))
    );

    const scalar qrDivDagEInf
    (
        qrDivDagDeltaMax / max(qrDivDagRefMax, SMALL)
    );

    qrDivDagError.primitiveFieldRef() =
        qrDivDagDelta / max(qrDivDagRefMax, SMALL);

    volScalarField::Boundary& qrDivDagErrorBf(qrDivDagError.boundaryFieldRef());
    const volScalarField::Boundary& qrDivDagBf(qrDivDag.boundaryField());
    const volScalarField::Boundary& qrDivDagExtBf(qrDivDagExt.boundaryField());

    forAll(qrDivDagErrorBf, patchi)
    {
        qrDivDagErrorBf[patchi] =
            (qrDivDagBf[patchi] - qrDivDagExtBf[patchi])
          / max(qrDivDagRefMax, SMALL);
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "Error measures" << nl
        << "    benchmarkType   = " << benchmarkType << nl
        << "    e_2(qrDag)      = " << qrDagE2 << nl
        << "    e_inf(qrDag)    = " << qrDagEInf << nl
        << "    e_2(qrDivDag)   = " << qrDivDagE2 << nl
        << "    e_inf(qrDivDag) = " << qrDivDagEInf << nl
        << endl;
}
