// Copyright (C) 2026 UChicago Argonne, LLC
// SPDX-License-Identifier: GPL-3.0-or-later
// See the top-level LICENSE file for the full license text.
#ifndef VISKANTA_PSI_H
#define VISKANTA_PSI_H

// ViskantaPsi.H
//
// Header-only evaluation of the nondimensional radiative-flux function Psi
// for radiative equilibrium between concentric spheres, following
// Viskanta & Crosbie (1967).
//
// No third-party libraries are required. Double precision is used by default;
// long double can be enabled with VISKANTA_PSI_USE_LONG_DOUBLE. Accuracy is
// controlled primarily by grid refinement and Richardson/Romberg extrapolation.
//
// Public interface:
//   double ViskantaPsi::calcPsi(double tau1, double tau2);
//
// where 0 < tau1 < tau2. The optically thin limiting point tau1=tau2=0
// returns Psi=1.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ViskantaPsi
{

#ifdef VISKANTA_PSI_USE_LONG_DOUBLE
using scalar = long double;
#else
using scalar = double;
#endif


// Euler-Mascheroni constant, used in the series expansion of En(x) for small x.
static const scalar EulerGamma(0.577215664901532860606512090082402431L);


struct Options
{
    // The first grid contains initialIntervals + 1 Chebyshev-Lobatto points.
    // Each refinement doubles the number of intervals exactly, which makes
    // the Richardson table use the standard factors 2^j - 1.
    std::size_t initialIntervals;
    int maxLevels;

    // Convergence tolerance for the fixed-point solution of Eq. (22).
    scalar iterationTolerance;
    int maxIterations;

    // Relative change required between the two most recent highest-order
    // Richardson estimates. This is an a-posteriori numerical criterion,
    // independent of tabulated literature values.
    scalar extrapolationTolerance;

    // If true, calcPsiDetailed throws when extrapolationTolerance is not met
    // before maxLevels is reached. If false, the best available extrapolated
    // value is returned with Result::converged=false.
    bool requireConvergence;

    Options()
    :
        initialIntervals(64),
        maxLevels(8),       // 65, 129, 257, 513, 1025, 2049, 4097, 8193 points
        iterationTolerance(2.0e-13L),
        maxIterations(100000),
        extrapolationTolerance(1.0e-9L),
        requireConvergence(true)
    {}

    static Options quick()
    {
        Options o;
        o.initialIntervals = 32;
        o.maxLevels = 4;    // up to 513 points
        o.iterationTolerance = 1.0e-12L;
        o.extrapolationTolerance = 1.0e-5L;
        o.requireConvergence = false;
        return o;
    }

    static Options highAccuracy()
    {
        return Options();
    }
};


struct Result
{
    scalar psi;
    scalar estimatedRelativeError;
    std::size_t intervals;
    int levels;
    bool converged;
    std::vector<scalar> rawPsi;
    std::vector<scalar> extrapolatedPsi;
};


namespace detail
{

inline scalar mag(const scalar x)
{
    return std::fabs(x);
}


// Generalized exponential integral
//
//   E_n(x) = integral_0^1 mu^(n-2) exp(-x/mu) dmu
//
// evaluated with the standard series / continued-fraction representation.
inline scalar En(const int n, const scalar x)
{
    if (n < 1 || x < 0.0L)
    {
        throw std::runtime_error("ViskantaPsi::En requires n >= 1 and x >= 0");
    }

    if (x == 0.0L)
    {
        if (n == 1)
        {
            return std::numeric_limits<scalar>::infinity();
        }

        return 1.0L/static_cast<scalar>(n - 1);
    }

    const int maxIt(1000);
    const scalar eps(32.0L*std::numeric_limits<scalar>::epsilon());
    const scalar fpMin(std::numeric_limits<scalar>::min()/eps);
    const int nm1(n - 1);

    if (x > 1.0L)
    {
        scalar b(x + static_cast<scalar>(n));
        scalar c(1.0L/fpMin);
        scalar d(1.0L/b);
        scalar h(d);

        for (int i = 1; i <= maxIt; ++i)
        {
            const scalar a
            (
                -static_cast<scalar>(i)*static_cast<scalar>(nm1 + i)
            );

            b += 2.0L;
            d = 1.0L/(a*d + b);
            c = b + a/c;
            const scalar delta(c * d);
            h *= delta;

            if (mag(delta - 1.0L) <= eps)
            {
                return (h * std::exp(-x));
            }
        }
    }
    else
    {
        scalar ans
        (
            (n != 1) ? (1.0L/static_cast<scalar>(nm1)) : (-std::log(x)-EulerGamma)
        );

        scalar fact(1.0L);

        for (int i = 1; i <= maxIt; ++i)
        {
            fact *= -x / static_cast<scalar>(i);

            scalar delta(0.0L);
            if (i != nm1)
            {
                delta = -fact/static_cast<scalar>(i - nm1);
            }
            else
            {
                scalar psi(-EulerGamma);
                for (int ii = 1; ii <= nm1; ++ii)
                {
                    psi += 1.0L / static_cast<scalar>(ii);
                }

                delta = fact * (-std::log(x) + psi);
            }

            ans += delta;
            if (mag(delta) <= eps*std::max(static_cast<scalar>(1.0), mag(ans)))
            {
                return ans;
            }
        }
    }

    throw std::runtime_error("ViskantaPsi::En failed to converge");
}


inline scalar radialRoot(const scalar tau, const scalar tau1)
{
    return std::sqrt(std::max(static_cast<scalar>(0.0), tau*tau - tau1*tau1));
}


// Viskanta & Crosbie (1967), Eq. (11)
inline scalar g2(const scalar tau, const scalar tau1, const scalar tau2)
{
    const scalar a(radialRoot(tau2, tau1));
    const scalar b(radialRoot(tau, tau1));
    const scalar s(a + b);

    return (tau2*En(2,tau2-tau) + En(3,tau2-tau) - a*En(2,s) - En(3,s));
}


// Viskanta & Crosbie (1967), Eq. (12)
inline scalar K(const scalar tau, const scalar t, const scalar tau1)
{
    const scalar s = radialRoot(tau, tau1) + radialRoot(t, tau1);
    return ((En(1,mag(tau-t)) - En(1,s)) * t);
}


// Viskanta & Crosbie (1967), Eq. (16)
inline scalar h2(const scalar tau, const scalar tau1, const scalar tau2)
{
    const scalar a(radialRoot(tau2, tau1));
    const scalar b(radialRoot(tau, tau1));
    const scalar s(a + b);
    const scalar dt(tau2 - tau);

    return
    (
        -tau*tau2*En(3,dt) + dt*En(4,dt) + En(5,dt) - a*b*En(3,s) - s*En(4,s) - En(5,s)
    );
}


// Viskanta & Crosbie (1967), Eq. (17)
inline scalar H(const scalar tau, const scalar t, const scalar tau1)
{
    const scalar a(radialRoot(tau, tau1));
    const scalar b(radialRoot(t, tau1));
    const scalar d(mag(tau - t));
    const scalar s(a + b);
    const scalar sign((tau > t) ? (1.0L) : ((tau < t) ? -1.0L : 0.0L));

    return ((tau*sign*En(2,d) + En(3,d) - a*En(2,s) - En(3,b) + a) * t);
}


struct DiscreteSolution
{
    std::vector<scalar> tau;
    std::vector<scalar> phi;
};


// Eight-point Gauss-Legendre quadrature on each grid interval.
static const scalar gx[8] =
{
   -0.960289856497536231683560868569L,
   -0.796666477413626739591553936476L,
   -0.525532409916328985817739049189L,
   -0.183434642495649804939476142360L,
    0.183434642495649804939476142360L,
    0.525532409916328985817739049189L,
    0.796666477413626739591553936476L,
    0.960289856497536231683560868569L
};


static const scalar gw[8] =
{
    0.101228536290376259152531354310L,
    0.222381034453374470544355994426L,
    0.313706645877887287337962201987L,
    0.362683783378361982965150449277L,
    0.362683783378361982965150449277L,
    0.313706645877887287337962201987L,
    0.222381034453374470544355994426L,
    0.101228536290376259152531354310L
};


inline DiscreteSolution solvePhi
(
    const scalar tau1,
    const scalar tau2,
    const std::size_t intervals,
    const Options& options
)
{
    if (!(tau1 > 0.0L && tau2 > tau1))
    {
        throw std::runtime_error("ViskantaPsi::solvePhi requires 0 < tau1 < tau2");
    }
    if (intervals < 4)
    {
        throw std::runtime_error("ViskantaPsi::solvePhi requires at least 4 intervals");
    }

    const std::size_t nGrid(intervals + 1);

    // Chebyshev-Lobatto points clustered near both spherical surfaces.
    std::vector<scalar> tau(nGrid);
    const scalar mid(0.5L*(tau1 + tau2));
    const scalar half(0.5L*(tau2 - tau1));
    const scalar pi(std::acos(-1.0L));

    for (std::size_t i = 0; i < nGrid; ++i)
    {
        tau[i] =
            mid
          - half
          * std::cos
            (
                pi*static_cast<scalar>(i) / static_cast<scalar>(intervals)
            );
    }

    // M_ij approximates integral K(tau_i,t) phi(t) dt with piecewise-linear
    // interpolation of phi. The singular point t=tau_i is always an interval
    // endpoint and is never sampled by Gauss-Legendre quadrature.
    std::vector<scalar> M(nGrid*nGrid, 0.0L);

    for (std::size_t i = 0; i < nGrid; ++i)
    {
        scalar* row = &M[i*nGrid];

        for (std::size_t j = 0; j < intervals; ++j)
        {
            const scalar left(tau[j]);
            const scalar right(tau[j + 1]);
            const scalar xm(0.5L * (left + right));
            const scalar xr(0.5L * (right - left));

            for (int q = 0; q < 8; ++q)
            {
                const scalar t(xm + xr * gx[q]);
                const scalar w(xr * gw[q]);
                const scalar f((t - left) / (right - left));
                const scalar kval(K(tau[i], t, tau1));

                row[j]   += w * kval * (1.0L - f);
                row[j+1] += w * kval * f;
            }
        }
    }

    std::vector<scalar> phi(nGrid, 0.0L);
    std::vector<scalar> phiNew(nGrid, 0.0L);

    // Zeroth approximation to Eq. (22): omit the integral term.
    for (std::size_t i = 0; i < nGrid; ++i)
    {
        phi[i] = g2(tau[i], tau1, tau2) / (2.0L * tau[i]);
    }

    bool converged(false);
    for (int iter = 0; iter < options.maxIterations; ++iter)
    {
        scalar maxRel(0.0L);

        for (std::size_t i = 0; i < nGrid; ++i)
        {
            const scalar* row = &M[i*nGrid];
            scalar integral(0.0L);

            for (std::size_t j = 0; j < nGrid; ++j)
            {
                integral += row[j]*phi[j];
            }

            phiNew[i] = (g2(tau[i], tau1, tau2) + integral) / (2.0L * tau[i]);

            const scalar scale(std::max(static_cast<scalar>(1.0e-28), mag(phiNew[i])));
            maxRel = std::max(maxRel, mag(phiNew[i] - phi[i]) / scale);
        }

        phi.swap(phiNew);

        if (maxRel < options.iterationTolerance)
        {
            converged = true;
            break;
        }
    }

    if (!converged)
    {
        throw std::runtime_error
        (
            "ViskantaPsi::solvePhi: successive approximation did not converge"
        );
    }

    DiscreteSolution result;
    result.tau.swap(tau);
    result.phi.swap(phi);
    return result;
}


inline scalar interpolatePhi
(
    const std::vector<scalar>& tau,
    const std::vector<scalar>& phi,
    const std::size_t j,
    const scalar t
)
{
    const scalar f((t - tau[j]) / (tau[j + 1] - tau[j]));
    return ((1.0L - f) * phi[j] + f * phi[j+1]);
}


inline scalar calcPsiSingle
(
    const scalar tau1,
    const scalar tau2,
    const std::size_t intervals,
    const Options& options
)
{
    const DiscreteSolution sol(solvePhi(tau1, tau2, intervals, options));
    const std::vector<scalar>& tau(sol.tau);
    const std::vector<scalar>& phi(sol.phi);

    scalar integral(0.0L);

    for (std::size_t j = 0; j < intervals; ++j)
    {
        const scalar left(tau[j]);
        const scalar right(tau[j+1]);
        const scalar xm(0.5L * (left + right));
        const scalar xr(0.5L * (right - left));

        for (int q = 0; q < 8; ++q)
        {
            const scalar t(xm + xr * gx[q]);
            const scalar w(xr * gw[q]);
            const scalar ph(interpolatePhi(tau, phi, j, t));
            integral += w * H(tau1, t, tau1) * ph;
        }
    }

    // Eq. (25), evaluated at tau=tau1.
    const scalar Q1(2.0L * (h2(tau1, tau1, tau2) + integral));

    // Relation used by the concentric-sphere case:
    //      Psi = -Q(tau1) / tau1^2.
    //
    //      Section 13.6 of:
    //          Michael F. Modest and Sandip Mazumder (2021).
    //          Radiative Heat Transfer, Fourth Edition
    //          Academic Press
    return (-Q1 / (tau1*tau1));
}

} // namespace detail


// Expose a fixed-grid evaluation for convergence studies and tests.
inline scalar calcPsiSingle
(
    const scalar tau1,
    const scalar tau2,
    const std::size_t intervals,
    const Options& options = Options::highAccuracy()
)
{
    if (tau1 == 0.0L && tau2 == 0.0L)
    {
        return 1.0L;
    }

    return detail::calcPsiSingle(tau1, tau2, intervals, options);
}


inline Result calcPsiDetailed
(
    const scalar tau1,
    const scalar tau2,
    const Options& options = Options::highAccuracy()
)
{
    if (tau1 == 0.0L && tau2 == 0.0L)
    {
        Result r;
        r.psi = 1.0L;
        r.estimatedRelativeError = 0.0L;
        r.intervals = 0;
        r.levels = 0;
        r.converged = true;
        r.rawPsi.push_back(1.0L);
        r.extrapolatedPsi.push_back(1.0L);

        return r;
    }

    if (!(tau1 > 0.0L && tau2 > tau1))
    {
        throw std::runtime_error
        (
            "ViskantaPsi::calcPsiDetailed requires 0 < tau1 < tau2 "
            "(or tau1=tau2=0 for the thin limit)"
        );
    }
    if (options.initialIntervals < 4 || options.maxLevels < 2)
    {
        throw std::runtime_error
        (
            "ViskantaPsi::calcPsiDetailed: invalid refinement options"
        );
    }

    Result result;
    result.psi = std::numeric_limits<scalar>::quiet_NaN();
    result.estimatedRelativeError = std::numeric_limits<scalar>::infinity();
    result.intervals = options.initialIntervals;
    result.levels = 0;
    result.converged = false;

    std::vector< std::vector<scalar> > richardson;
    scalar previousBest = std::numeric_limits<scalar>::quiet_NaN();

    std::size_t intervals = options.initialIntervals;

    for (int level = 0; level < options.maxLevels; ++level)
    {
        const scalar raw(detail::calcPsiSingle(tau1, tau2, intervals, options));

        result.rawPsi.push_back(raw);

        std::vector<scalar> row;
        row.push_back(raw);

        for (int j = 1; j <= level; ++j)
        {
            const scalar factor(std::ldexp(1.0L, j)); // exactly 2^j
            const scalar refined
            (
                row[j-1] + (row[j-1] - richardson[level-1][j-1]) / (factor - 1.0L)
            );

            row.push_back(refined);
        }

        richardson.push_back(row);
        const scalar best(row.back());
        result.extrapolatedPsi.push_back(best);

        result.psi = best;
        result.intervals = intervals;
        result.levels = level + 1;

        if (level >= 2)
        {
            const scalar scale
            (
                std::max(static_cast<scalar>(1.0e-30), detail::mag(best))
            );

            result.estimatedRelativeError = detail::mag(best - previousBest) / scale;

            if (result.estimatedRelativeError < options.extrapolationTolerance)
            {
                result.converged = true;
                break;
            }
        }

        previousBest = best;
        intervals *= 2;
    }

    if (!result.converged && options.requireConvergence)
    {
        throw std::runtime_error
        (
            "ViskantaPsi::calcPsiDetailed: requested extrapolation tolerance "
            "was not reached; increase maxLevels or relax the tolerance"
        );
    }

    return result;
}


inline scalar calcPsiLongDouble
(
    const scalar tau1,
    const scalar tau2,
    const Options& options = Options::highAccuracy()
)
{
    return calcPsiDetailed(tau1, tau2, options).psi;
}

// Stable public interface intended for direct use from OpenFOAM.
inline double calcPsi(const double tau1, const double tau2)
{
    const scalar psi
    (
        calcPsiLongDouble
        (
            static_cast<scalar>(tau1),
            static_cast<scalar>(tau2),
            Options::highAccuracy()
        )
    );

    return static_cast<double>(psi);
}

} // namespace ViskantaPsi

#endif // VISKANTA_PSI_H
