// Copyright (C) 2026 UChicago Argonne, LLC
// SPDX-License-Identifier: GPL-3.0-or-later
// See the top-level LICENSE file for the full license text.
#include "ViskantaPsi.H"

#include <cmath>
#include <iomanip>
#include <iostream>

// Selected rows from Viskanta & Crosbie (1967), Table 2(b), tau1/tau2=0.5.
// The paper tabulates -Q(tau1).  For the no-generation radiative-equilibrium
// problem, Psi = -Q(tau1)/tau1^2.
int main()
{
    struct Row { long double tau2, radiusRatio, publishedNegQ; };

    const Row rows[] =
    {
        // Table 2(a): tau1/tau2 = 0.1
        // tau2, R1/R2, published -Q(tau1)
        {  0.1L, 0.10L, 0.00009970L },
        {  0.5L, 0.10L, 0.002461L   },
        {  1.0L, 0.10L, 0.009680L   },
        {  5.0L, 0.10L, 0.2079L     },
        { 10.0L, 0.10L, 0.6839L     },

        // Table 2(b): tau1/tau2 = 0.5
        // tau2, R1/R2, published -Q(tau1)
        {  0.1L, 0.50L, 0.002475L },
        {  0.5L, 0.50L, 0.05930L  },
        {  1.0L, 0.50L, 0.2244L   },
        {  2.0L, 0.50L, 0.8006L   },
        {  5.0L, 0.50L, 3.623L    },
        { 10.0L, 0.50L, 9.585L    },
        { 20.0L, 0.50L, 22.50L    },

        // Table 2(c): tau1/tau2 = 0.9
        // tau2, R1/R2, published -Q(tau1)
        {  0.1L, 0.90L, 0.008056L },
        {  0.5L, 0.90L, 0.1970L   },
        {  1.0L, 0.90L, 0.7662L   },
        {  2.0L, 0.90L, 2.898L    },
        {  5.0L, 0.90L, 15.44L    },
        { 10.0L, 0.90L, 49.22L    },
        { 20.0L, 0.90L, 139.7L    },

        // Table 2(d): tau1/tau2 = 0.95
        // tau2, R1/R2, published -Q(tau1)
        {  0.1L, 0.95L, 0.008995L },
        {  0.5L, 0.95L, 0.2219L   },
        {  1.0L, 0.95L, 0.8732L   },
        {  2.0L, 0.95L, 3.379L    },
        {  5.0L, 0.95L, 19.18L    },
        { 10.0L, 0.95L, 66.42L    },
        { 20.0L, 0.95L, 209.7L    },
        { 40.0L, 0.95L, 592.2L    }
    };

    bool ok(true);

    // ViskantaPsi::Options ops(ViskantaPsi::Options::highAccuracy());
    ViskantaPsi::Options ops(ViskantaPsi::Options::quick());

    std::cout << "tau2,tau1ByTau2,publishedNegQ,calculatedNegQ,"
                 "difference,relativeDifference,isOK"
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

        const long double calcNegQ(psi*tau1*tau1);

        const long double diff(calcNegQ - rows[i].publishedNegQ);
        const long double relError(std::fabs(diff / rows[i].publishedNegQ));

        // Published values contain only a few significant digits and are not
        // used as numerical reference values. This test checks replication
        // at the level supported by the publication.
        if (relError > 5.0e-3L)
        {
            ok = false;
        }

        std::cout << rows[i].tau2 << ','
                  << rows[i].radiusRatio << ','
                  << rows[i].publishedNegQ << ','
                  << calcNegQ << ','
                  << diff << ','
                  << relError << ','
                  << ok
                  << std::endl;
    }
    
    std::cout << std::endl;

    return ok ? 0 : 1;
}
