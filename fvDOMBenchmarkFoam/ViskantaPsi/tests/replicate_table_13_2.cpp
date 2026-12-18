// Copyright (C) 2026 UChicago Argonne, LLC
// SPDX-License-Identifier: GPL-3.0-or-later
// See the top-level LICENSE file for the full license text.
#include "ViskantaPsi.H"

#include <cmath>
#include <iomanip>
#include <iostream>

// Literature values from Table 13.2 of
//      Michael F. Modest and Sandip Mazumder (2021).
//      Radiative Heat Transfer, Fourth Edition
//      Academic Press
// are intentionally used only as a replication/sanity check.
// They are not used by ViskantaPsi.H,
// and are not treated as high-precision reference values.
int main()
{
    struct Row { long double tau2, radiusRatio, publishedPsi; };

    const Row rows[] =
    {
        // Table 13.2
        // tau2, R1/R2, published Psi
        {  0.0L, 0.1L,  1.0000L},
        {  0.0L, 0.5L,  1.0000L},
        {  0.0L, 0.9L,  1.0000L},
        {  0.1L, 0.1L,  0.9970L},
        {  0.1L, 0.5L,  0.9900L},
        {  0.1L, 0.9L,  0.9946L},
        {  0.5L, 0.1L,  0.9844L},
        {  0.5L, 0.5L,  0.9488L},
        {  0.5L, 0.9L,  0.9728L},
        {  1.0L, 0.1L,  0.9680L},
        {  1.0L, 0.5L,  0.8976L},
        {  1.0L, 0.9L,  0.9459L},
        {  2.0L, 0.5L,  0.8006L},
        {  2.0L, 0.9L,  0.8944L},
        {  5.0L, 0.1L,  0.8316L},
        {  5.0L, 0.5L,  0.5797L},
        {  5.0L, 0.9L,  0.7625L},
        { 10.0L, 0.1L,  0.6839L},
        { 10.0L, 0.5L,  0.3834L},
        { 10.0L, 0.9L,  0.6077L},
        { 20.0L, 0.5L,  0.2250L},
        { 20.0L, 0.9L,  0.4312L}
    };

    bool ok(true);

    // ViskantaPsi::Options ops(ViskantaPsi::Options::highAccuracy());
    ViskantaPsi::Options ops(ViskantaPsi::Options::quick());

    std::cout << "tau2,R1ByR2,publishedPsi,calculatedPsi,difference,isOK"
              << std::endl;

              std::cout << std::setprecision(12);

    for (std::size_t i = 0; i < sizeof(rows)/sizeof(rows[0]); ++i)
    {
        const long double tau1(rows[i].radiusRatio * rows[i].tau2);

        const long double psi
        (
            (rows[i].tau2 == 0.0L)
          ? ViskantaPsi::calcPsiDetailed(0.0L, 0.0L, ops).psi
          : ViskantaPsi::calcPsiDetailed(tau1, rows[i].tau2, ops).psi
        );

        const long double diff(psi - rows[i].publishedPsi);

        // The table has four decimal places and the underlying source values
        // are themselves numerical. Allow a small publication-level band.
        if (std::fabs(diff) > 8.0e-4L)
        {
            ok = false;
        }

        std::cout << rows[i].tau2 << ','
                  << rows[i].radiusRatio << ','
                  << rows[i].publishedPsi << ','
                  << psi << ','
                  << diff << ','
                  << ok
                  << std::endl;
    }

    std::cout << std::endl;

    return ok ? 0 : 1;
}
