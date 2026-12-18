qrMedium == dimensionedVector(dimMass/pow3(dimTime), Zero);

volVectorField::Boundary& qrMediumBf(qrMedium.boundaryFieldRef());

for (label rayi = 0; rayi < dom.nRay(); rayi++)
{
    const radiation::radiativeIntensityRay& IRay(dom.IRay(rayi));
    const volScalarField& I(IRay.I());

    // Internal field
    qrMedium.primitiveFieldRef() += I.primitiveField() * IRay.dAve();

    // Boundary field
    forAll(qrMediumBf, patchi)
    {
        qrMediumBf[patchi] += I.boundaryField()[patchi] * IRay.dAve();
    }
}
