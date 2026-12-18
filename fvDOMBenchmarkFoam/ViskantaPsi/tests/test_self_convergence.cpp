// Copyright (C) 2026 UChicago Argonne, LLC
// SPDX-License-Identifier: GPL-3.0-or-later
// See the top-level LICENSE file for the full license text.
#include "ViskantaPsi.H"

#include <cmath>
#include <iomanip>
#include <iostream>

int main()
{
    struct Case { long double tau1, tau2; const char* name; };

    const Case cases[] =
    {
        {0.05L, 0.1L, "thin"},
        {0.5L,  1.0L, "intermediate"},
        {5.0L, 10.0L, "thick"}
    };

    bool ok(true);

    for (std::size_t c = 0; c < sizeof(cases)/sizeof(cases[0]); ++c)
    {
        ViskantaPsi::Options ops(ViskantaPsi::Options::highAccuracy());
        // ops.requireConvergence = false;

        const ViskantaPsi::Result result
        (
            ViskantaPsi::calcPsiDetailed(cases[c].tau1, cases[c].tau2, ops)
        );

        // The high-accuracy preset is expected to reach 1e-9 for these
        // representative cases on standard IEEE/x87 long-double platforms.
        if (!(result.estimatedRelativeError < 2.0e-9L))
        {
            ok = false;
        }

        std::cout << std::setprecision(18)
                  << cases[c].name << ": Psi=" << result.psi
                  << ", estimatedRelError=" << result.estimatedRelativeError
                  << ", intervals=" << result.intervals
                  << ", converged=" << result.converged
                  << ", isOK=" << ok
                  << std::endl;
    }

    return ok ? 0 : 1;
}
