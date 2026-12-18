/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 UChicago Argonne, LLC
-------------------------------------------------------------------------------
License
    This file is part of fvDOMExt, an unofficial extension of OpenFOAM.

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

Application
    fvDOMBenchmarkFoam

Description
    Verification solver for canonical fvDOM radiative-transfer benchmarks.
    The supported benchmark types are parallel isothermal plates and
    concentric isothermal spheres.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "solidThermo.H"
#include "radiationModel.H"
#include "simpleControl.H"
#include "fvDOM.H"
#include "P1.H"
#include "constants.H"
#include "MeshedSurface.H"
#include "MeshedSurfacesFwd.H"
#include "fileName.H"
#include "foamVtkSurfaceWriter.H"
#include "interpolateXY.H"

#include "ViskantaPsi/ViskantaPsi.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "fvDOMBenchmarkFoam is a verification solver for canonical fvDOM "
        "radiative-transfer benchmarks. "
        "The supported benchmark types are parallel isothermal plates and "
        "concentric isothermal spheres.\n"
    );

    // Optional solid-angle geometry output
    argList::addBoolOption
    (
        "writeSolidAngles",
        "Write solid-angle geometries"
    );

    #define NO_CONTROL
    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createFields.H"

    // Enforce that the fvDOM radiation model is used
    if (!isA<radiation::fvDOM>(radiation()))
    {
        FatalErrorInFunction
            << "fvDOMBenchmarkFoam requires the fvDOM radiation model."
            << nl
            << "    Selected radiation model: "
            << radiation().type()
            << exit(FatalError);
    }

    const radiation::fvDOM& dom(refCast<const radiation::fvDOM>(radiation()));

    if (args.found("writeSolidAngles"))
    {
        #include "writeSolidAngles.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting iterations\n" << endl;

    simpleControl simple(mesh);

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        while (simple.correctNonOrthogonal())
        {
            #include "solveRadiation.H"
        }

        #include "updateRadFlux.H"

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    #include "updateOpticalCoordinate.H"
    #include "updateNondimensionalSolutions.H"
    #include "updateErrors.H"

    runTime.write();

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
