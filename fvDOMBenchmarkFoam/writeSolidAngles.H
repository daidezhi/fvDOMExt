if (Pstream::master())
{
    const fileName outputDir
    (
        args.globalPath() / functionObject::outputPrefix / "solidAngles"
    );

    Info<< "Writing "<< dom.nRay() <<" solid angles to "
        << functionObject::outputPrefix/outputDir.name()
        << endl;

    // Prepare surface mesh and fields for solid angles
    const label nSolidAngleFaces(5 * dom.nRay());
    const label nSolidAnglePoints(5 * dom.nRay());
    faceList solidAngleFaces(nSolidAngleFaces);
    pointField solidAnglePoints(nSolidAnglePoints);
    pointField solidAngleExplodedPoints(nSolidAnglePoints);
    scalarField solidAngleIDs(nSolidAngleFaces);
    vectorField solidAngleDirections(nSolidAngleFaces);
    scalarField solidAngleOmegas(nSolidAngleFaces);

    const label nTheta(dom.nTheta());
    const label nPhi(dom.nPhi());

    // Generate sequence of
    // $4 * {1,2,...,nTheta/2-1,nTheta/2,nTheta/2,nTheta/2-1,...,2,1}$
    // from +z to -z
    labelList nPhis(nTheta);
    for (label i = 1; i <= label(0.5*nTheta); i++)
    {
        nPhis[i-1] = label(4*i);
        nPhis[nTheta-i] = nPhis[i-1];
    }

    const scalar deltaTheta = Foam::constant::mathematical::pi / scalar(nTheta);

    label rayi = 0;

    for (label n = 1; n <= nTheta; n++)
    {
        const label nPhi4m(nPhi < 0 ? nPhis[n-1] : 4*nPhi);

        const scalar deltaPhi = 2.0*Foam::constant::mathematical::pi / scalar(nPhi4m);
        
        for (label m = 1; m <= nPhi4m; m++)
        {
            const radiation::radiativeIntensityRay& IRay(dom.IRay(rayi));

            const label rayi5(5 * rayi);

            solidAngleFaces[  rayi5] = face({  rayi5, rayi5+2, rayi5+1});
            solidAngleFaces[rayi5+1] = face({  rayi5, rayi5+3, rayi5+2});
            solidAngleFaces[rayi5+2] = face({  rayi5, rayi5+4, rayi5+3});
            solidAngleFaces[rayi5+3] = face({  rayi5, rayi5+4, rayi5+1});
            solidAngleFaces[rayi5+4] = face({rayi5+1, rayi5+2, rayi5+3, rayi5+4});

            solidAngleDirections[  rayi5] = vector::zero;
            solidAngleDirections[rayi5+1] = vector::zero;
            solidAngleDirections[rayi5+2] = vector::zero;
            solidAngleDirections[rayi5+3] = vector::zero;
            solidAngleDirections[rayi5+4] = IRay.d();

            solidAngleOmegas[  rayi5] = IRay.omega();
            solidAngleOmegas[rayi5+1] = IRay.omega();
            solidAngleOmegas[rayi5+2] = IRay.omega();
            solidAngleOmegas[rayi5+3] = IRay.omega();
            solidAngleOmegas[rayi5+4] = IRay.omega();

            solidAngleIDs[  rayi5] = scalar(rayi);
            solidAngleIDs[rayi5+1] = scalar(rayi);
            solidAngleIDs[rayi5+2] = scalar(rayi);
            solidAngleIDs[rayi5+3] = scalar(rayi);
            solidAngleIDs[rayi5+4] = scalar(rayi);

            scalar thetaI = scalar(2*n-1) * deltaTheta / 2.0;
            scalar phiI = scalar(2*m-1) * deltaPhi / 2.0;

            solidAnglePoints[rayi5] = point::zero + (1e-5) * IRay.d();

            solidAnglePoints[rayi5+1] = point
            (
                Foam::sin(thetaI+0.5*deltaTheta)*Foam::sin(phiI-0.5*deltaPhi),
                Foam::sin(thetaI+0.5*deltaTheta)*Foam::cos(phiI-0.5*deltaPhi),
                Foam::cos(thetaI+0.5*deltaTheta)
            );

            solidAnglePoints[rayi5+2] = point
            (
                Foam::sin(thetaI-0.5*deltaTheta)*Foam::sin(phiI-0.5*deltaPhi),
                Foam::sin(thetaI-0.5*deltaTheta)*Foam::cos(phiI-0.5*deltaPhi),
                Foam::cos(thetaI-0.5*deltaTheta)
            );

            solidAnglePoints[rayi5+3] = point
            (
                Foam::sin(thetaI-0.5*deltaTheta)*Foam::sin(phiI+0.5*deltaPhi),
                Foam::sin(thetaI-0.5*deltaTheta)*Foam::cos(phiI+0.5*deltaPhi),
                Foam::cos(thetaI-0.5*deltaTheta)
            );

            solidAnglePoints[rayi5+4] = point
            (
                Foam::sin(thetaI+0.5*deltaTheta)*Foam::sin(phiI+0.5*deltaPhi),
                Foam::sin(thetaI+0.5*deltaTheta)*Foam::cos(phiI+0.5*deltaPhi),
                Foam::cos(thetaI+0.5*deltaTheta)
            );

            for (label i = 0; i < 5; i++)
            {
                solidAngleExplodedPoints[rayi5+i]
              = solidAnglePoints[rayi5+i] + 0.25 * IRay.d();
            }

            rayi++;
        }
    }

    
    {
        faceList solidAngleFacesClean(solidAngleFaces);
        labelList pointToUnique;

        // Merge duplicated points and update point labels of faces
        inplaceMergePoints<pointField>
        (
            solidAnglePoints, 1e-8, false, pointToUnique
        );

        forAll (solidAngleFacesClean, facei)
        {
            face& fa(solidAngleFacesClean[facei]);

            forAll (fa, pointi)
            {
                fa[pointi] = pointToUnique[fa[pointi]];
            }
        }

        // Write
        vtk::surfaceWriter solidAngleWriter
        (
            solidAnglePoints,
            solidAngleFacesClean,
            vtk::formatType::APPEND_BASE64,
            outputDir/word("solidAngles")
        );

        solidAngleWriter.writeGeometry();
        solidAngleWriter.beginCellData(3);
        solidAngleWriter.write(word("id"), solidAngleIDs);
        solidAngleWriter.write(word("d"), solidAngleDirections);
        solidAngleWriter.write(word("omega"), solidAngleOmegas);
    }

    {
        faceList solidAngleFacesClean(solidAngleFaces);
        labelList pointToUnique;

        // Merge duplicated points and update point labels of faces
        inplaceMergePoints<pointField>
        (
            solidAngleExplodedPoints, 1e-8, false, pointToUnique
        );

        forAll (solidAngleFacesClean, facei)
        {
            face& fa(solidAngleFacesClean[facei]);

            forAll (fa, pointi)
            {
                fa[pointi] = pointToUnique[fa[pointi]];
            }
        }

        // Write
        vtk::surfaceWriter solidAngleWriter
        (
            solidAngleExplodedPoints,
            solidAngleFacesClean,
            vtk::formatType::APPEND_BASE64,
            outputDir/word("explodedSolidAngles")
        );

        solidAngleWriter.writeGeometry();
        solidAngleWriter.beginCellData(3);
        solidAngleWriter.write(word("id"), solidAngleIDs);
        solidAngleWriter.write(word("d"), solidAngleDirections);
        solidAngleWriter.write(word("omega"), solidAngleOmegas);
    }

    Info << endl;
}
