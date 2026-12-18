{
    radiation->correct();

    if (isConcentricSpheres)
    {
        // Radiative equilibrium: G = 4 sigma T^4
        T =
            Foam::pow
            (
                dom.G() / (4.0 * Foam::constant::physicoChemical::sigma),
                0.25
            );
    }
}
