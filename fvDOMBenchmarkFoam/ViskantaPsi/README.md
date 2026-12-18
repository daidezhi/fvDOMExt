<h1 align="left"><code>ViskantaPsi</code></h1>


## 1. Overview

`ViskantaPsi` is a header-only C++ package for evaluating the nondimensional radiative-flux function $\Psi$ for radiative equilibrium in an absorbing-emitting gray medium between concentric spheres ($r = R_1$, $r = R_2$, and $R_1 < R_2$). The library directly implements the integral formulations established by Viskanta and Crosbie (1967) [[1]](#1), which are detailed in **Section 13.6** of Modest and Mazumder's *Radiative Heat Transfer* (4th Edition, 2021) [[2]](#2). Rather than relying on tabulated numerical inputs (e.g., Table 13.2 of [[2]](#2)), ViskantaPsi computes $\Psi$ dynamically from first principles. It serves as a high-precision tool for verification and benchmarking.

> [!Caution]
> The package evaluates $\Psi$ for the concentric-sphere, gray, absorbing-emitting, radiative-equilibrium problem with no internal heat generation. It is not a general radiative-transfer solver.


## 2. Quick Start

```cpp
#define VISKANTA_PSI_USE_LONG_DOUBLE // optional: use long double internally
#include "ViskantaPsi.H"
#include <iostream>

int main()
{
    const double tau1(0.5);
    const double tau2(1.0);
    const double psi(ViskantaPsi::calcPsi(tau1, tau2));

    std::cout << "Psi = " << psi << std::endl;

    return 0;
}
```

The two-argument `calcPsi()` interface is intentionally kept simple for use inside other packages, e.g., OpenFOAM.


## 3. Highlights

- Single header: `ViskantaPsi.H`
- Standard C++ only
- C++11 compatible
- Standard `double` arithmetic by default, with optional `long double` via `VISKANTA_PSI_USE_LONG_DOUBLE`
- Chebyshev-Lobatto spatial points with boundary clustering
- Gauss-Legendre panel integration
- Successive solution of the singular Fredholm equation
- Systematic grid refinement
- Richardson/Romberg extrapolation to zero grid spacing
- A-posteriori self-convergence estimate independent of literature tables
- Tests that reproduce selected values from:
  - Viskanta & Crosbie (1967) [[1]](#1);
  - the zero-optical-thickness limit; and
  - the tabulated values in the Table 13.2 of [[2]](#2).
- GNU General Public License, version 3 or later (as part of fvDOMExt; see the [top-level LICENSE](../../LICENSE)).

The published tables are used only as replication checks. They are **not** used by the algorithm and are not treated as high-precision numerical references.


## 4. Governing Relations

For the no-internal-generation radiative-equilibrium problem, the universal function $\phi(\tau)$ satisfies Viskanta and Crosbie's Fredholm equation

$$
\phi(\tau) = \frac{1}{2 \tau} \left(g_2(\tau) + \int_{\tau_1}^{\tau_2}{K(\tau,t) \phi(t) dt}\right).
$$

Once $\phi$ is obtained, the flux integral at the inner sphere ($r = R_1$) is

$$
Q(\tau_1) = 2 \left(h_2(\tau_1) + \int_{\tau_1}^{\tau_2}{H(\tau_1,t) \phi(t) dt}\right),
$$

and

$$
\Psi = -\frac{Q(\tau_1)}{\tau_1^2},
$$

where $\tau_1 = \kappa R_1$ and $\tau_2 = \kappa R_2$.


## 5. API & Options

+ `double ViskantaPsi::calcPsi(double tau1, double tau2);`
    + Simple two-argument interface for embedding in other codes.
+ Options of calculation mode:
    + `Options::quick()`: low-cost evaluation mode.
    + `Options::highAccuracy()`: default high-accuracy evaluation (larger grids, stricter self-convergence).
+ Compile-time macro:
    + `VISKANTA_PSI_USE_LONG_DOUBLE`: switch internal arithmetic to long double.

> [!Note]
> Consult `ViskantaPsi.H` for additional overloads, Options fields, and debugging helpers.


## 6. Accuracy Strategy

The base discretization is refined with an exact factor of two in the number of intervals. If $S_k$ denotes the numerical $\Psi$ on refinement level $k$, a Richardson table is formed as

$$
R_{k,0} = S_k, \quad R_{k,j} = R_{k,j-1} + \frac{R_{k,j-1}-R_{k-1,j-1}}{2^j-1}.
$$

The highest-order entry on each level is the zero-grid-spacing estimate. Convergence is assessed from the relative change between successive highest-order entries.

The default high-accuracy settings use 64 initial intervals and at most eight levels, ending at 8192 intervals (8193 points). The default requested relative self-convergence is `1e-9`.

For three representative cases, the current implementation reaches estimated relative self-convergence of approximately `2.7e-10` to `5.2e-10`; see `results/self_convergence.txt`. This is an a-posteriori discretization estimate, not a claim of mathematically guaranteed machine precision.

The default build uses `double`, which is also the normal OpenFOAM `scalar` type. Defining `VISKANTA_PSI_USE_LONG_DOUBLE` before including the header switches the internal arithmetic to `long double` without introducing a third-party dependency. The main accuracy gain comes from systematic grid refinement and Richardson/Romberg extrapolation rather than from extended precision alone.


## 7. Build

With `make`:

| Target / Option | Purpose / Action | Dependencies |
| :--- | :--- | :--- |
| **`all`** | **Default build target.** Builds all three executable binaries. | `$(BIN)/test_self_convergence`, `$(BIN)/replicate_viskanta_crosbie_1967`, `$(BIN)/replicate_table_13_2` |
| **`replicate`** | Builds everything and runs an external script (`./scripts/replicate_all.sh`) to generate **all results**. | `all` |
| **`clean`** | Deletes the build directory (`$(BIN)`) and any generated `results` folders. | *None* |

> [!Note]
> **Makefile Variables & Settings:**
> * **Compiler (`CXX`)**: `CXX ?= g++`
> * **Flags (`CXXFLAGS`)**: `CXXFLAGS ?= -O3 -std=c++11 -Wall -Wextra -pedantic`
> * **Output Path (`BIN`)**: Sets the build destination to the **`build`** directory


## 8. Replication & Results

### 8.1 Table 2 of Viskanta & Crosbie (1967) [[1]](#1)

```bash
./build/replicate_viskanta_crosbie_1967
```

This reproduces Table 2 from Viskanta and Crosbie (1967) [[1]](#1), which reports $-Q(\tau_1)$.

> [!Caution]
> The published values are used only as an independent replication check. They are reported with a limited number of significant digits and are therefore not treated as high-precision reference values. Numerical convergence of `ViskantaPsi` is assessed independently through successive grid refinement.

> [!Note]
> `Options::quick()` provides a low-cost evaluation that remains close to the high-accuracy result over the tested parameter range. The largest relative difference observed for the Viskanta-Crosbie Table 2 cases is approximately $5.5 \times 10^{-5}$. `Options::highAccuracy()` is recommended for reference calculations and literature replication.


<details>
<summary>Click to view replication table</summary>

- Machine: `g++ 13.3.0`, `Linux Mint 22.2 Cinnamon`, `AMD Ryzen 9 9950X`
- Options: `Options::highAccuracy()`

| $\tau_2$ | $\tau_1/\tau_2$ | $(-Q)_{\mathrm{ref}}$ | $(-Q)_{\mathrm{calc}}$ | $\Delta (-Q)=(-Q)_{\mathrm{calc}}-(-Q)_{\mathrm{ref}}$ | $\|\frac{\Delta (-Q)}{(-Q)_{\mathrm{ref}}}\times100\%$ |
| ---: | ---: | :------: | :---------------: | :----------------: | :-------: |
| 0.1  |  0.1 | 9.97e-05 | 9.96902801398e-05 | -9.71986023423e-09 | 0.009749% |
| 0.5  |  0.1 | 0.002461 |  0.00246061961594 | -3.80384062222e-07 | 0.015456% |
| 1.0  |  0.1 |  0.00968 |  0.00967920414113 | -7.95858867308e-07 | 0.008222% |
| 5.0  |  0.1 |  0.2079  |   0.207989011399  |  8.90113994074e-05 | 0.042815% |
| 10.0 |  0.1 |  0.6839  |   0.684239819725  |  0.000339819724811 | 0.049689% |
| 0.1  |  0.5 | 0.002475 |  0.00247459179128 | -4.08208716692e-07 | 0.016493% |
| 0.5  |  0.5 |  0.0593  |  0.0592976759967  | -2.32400328902e-06 | 0.003919% |
| 1.0  |  0.5 |  0.2244  |   0.224393135621  | -6.86437949916e-06 | 0.003059% |
| 2.0  |  0.5 |  0.8006  |   0.800583567287  | -1.64327132526e-05 | 0.002053% |
| 5.0  |  0.5 |   3.623  |   3.62363392312   |  0.000633923120712 | 0.017497% |
| 10.0 |  0.5 |   9.585  |   9.58539352916   |  0.00039352916123  | 0.004106% |
| 20.0 |  0.5 |   22.5   |   22.4711532608   |  -0.0288467391517  | 0.128208% |
| 0.1  |  0.9 | 0.008056 |  0.00805557735301 | -4.22646993153e-07 | 0.005246% |
| 0.5  |  0.9 |   0.197  |   0.196971634244  | -2.83657564765e-05 | 0.014399% |
| 1.0  |  0.9 |  0.7662  |   0.766152748922  | -4.72510777984e-05 | 0.006167% |
| 2.0  |  0.9 |   2.898  |   2.89787353646   |  -0.00012646354442 | 0.004364% |
| 5.0  |  0.9 |   15.44  |   15.4393311561   | -0.000668843942236 | 0.004332% |
| 10.0 |  0.9 |   49.22  |   49.2175509553   |  -0.00244904472156 | 0.004976% |
| 20.0 |  0.9 |   139.7  |   139.699988009   | -1.19906135588e-05 | 0.000009% |
| 0.1  | 0.95 | 0.008995 |  0.0089953614073  |  3.61407298194e-07 | 0.004018% |
| 0.5  | 0.95 |  0.2219  |   0.221934497608  |  3.44976084667e-05 | 0.015546% |
| 1.0  | 0.95 |  0.8732  |   0.873159852802  | -4.01471983113e-05 | 0.004598% |
| 2.0  | 0.95 |   3.379  |   3.37905503125   |  5.5031254536e-05  | 0.001629% |
| 5.0  | 0.95 |   19.18  |   19.1840077706   |  0.00400777062339  | 0.020896% |
| 10.0 | 0.95 |   66.42  |   66.4186137275   |  -0.00138627252775 | 0.002087% |
| 20.0 | 0.95 |   209.7  |   209.675349353   |   -0.024650646687  | 0.011755% |
| 40.0 | 0.95 |   592.2  |    592.16124833   |  -0.0387516695049  | 0.006544% |

</details>


<details>
<summary>Click to view the difference between <code>Options::quick()</code> and <code>Options::highAccuracy()</code> modes</summary>

| $\tau_2$ | $\tau_1/\tau_2$ | $(-Q)_{\mathrm{quick}}$ | $(-Q)_{\mathrm{high}}$ | $\Delta (-Q)=(-Q)_{\mathrm{quick}}-(-Q)_{\mathrm{high}}$ | $\|{\Delta (-Q)}/{(-Q)_{\mathrm{high}}}\|$ |
| ---: | ---: | :---------------: | :---------------: | :-------------------: | :------------------: |
|  0.1 |  0.1 | 9.96902798938e-05 | 9.96902801398e-05 | -2.46000011268517E-13 |   2.467642892803E-09 |
|  0.5 |  0.1 | 0.00246061958685  |  0.00246061961594 | -2.90899999401406E-11 | 1.18222254881227E-08 |
|  1.0 |  0.1 | 0.00967920392797  |  0.00967920414113 | -2.13160000067658E-10 | 2.20224717817319E-08 |
|  5.0 |  0.1 |  0.207989071352   |   0.207989011399  |  5.99530000089388E-08 | 2.88250805202044E-07 |
| 10.0 |  0.1 |   0.68425312174   |   0.684239819725  |  1.33020149999386E-05 | 1.94405742204315E-05 |
|  0.1 |  0.5 | 0.00247459180518  |  0.00247459179128 |  1.39000000745626E-11 | 5.61708808844498E-09 |
|  0.5 |  0.5 |  0.0592976759001  |  0.0592976759967  | -9.65999988333799E-11 |  1.6290688835555E-09 |
|  1.0 |  0.5 |   0.22439313478   |   0.224393135621  |  -8.4099999186904E-10 |  3.7478864473354E-09 |
|  2.0 |  0.5 |  0.800583558652   |   0.800583567287  | -8.63499993730699E-09 | 1.07858820617179E-08 |
|  5.0 |  0.5 |   3.62363364794   |   3.62363392312   | -2.75179999675856E-07 | 7.59403420748756E-08 |
| 10.0 |  0.5 |   9.58539603525   |   9.58539352916   |  2.50609000040924E-06 | 2.61448838045657E-07 |
| 20.0 |  0.5 |   22.4723997087   |   22.4711532608   |  1.24644789999806E-03 | 5.54687997332312E-05 |
|  0.1 |  0.9 | 0.00805557735447  |  0.00805557735301 |  1.46000052325679E-12 | 1.81240953848113E-10 |
|  0.5 |  0.9 |  0.196971634504   |   0.196971634244  |  2.59999993756921E-10 | 1.31998698571412E-09 |
|  1.0 |  0.9 |  0.766152751816   |   0.766152748922  |  2.89399992858819E-09 | 3.77731455334479E-09 |
|  2.0 |  0.9 |   2.89787353582   |   2.89787353646   | -6.40000052953837E-10 | 2.20851615814696E-10 |
|  5.0 |  0.9 |   15.4393311441   |   15.4393311561   | -1.19999992165276E-08 | 7.77235690795224E-10 |
| 10.0 |  0.9 |   49.2175507953   |   49.2175509553   | -1.59999999027605E-07 | 3.25087282731558E-09 |
| 20.0 |  0.9 |   139.699985958   |   139.699988009   | -2.05099999561753E-06 | 1.46814615008084E-08 |
|  0.1 | 0.95 | 0.00899536140775  |  0.0089953614073  |  4.50001147456192E-13 | 5.00259108089868E-11 |
|  0.5 | 0.95 |  0.221934497682   |   0.221934497608  |  7.40000005716723E-11 | 3.33431716877011E-10 |
|  1.0 | 0.95 |  0.873159853569   |   0.873159852802  |  7.67000019052944E-10 | 8.78418787340731E-10 |
|  2.0 | 0.95 |   3.37905504033   |   3.37905503125   |  9.07999986310415E-09 |  2.6871417538723E-09 |
|  5.0 | 0.95 |   19.1840080603   |   19.1840077706   |  2.89699997324533E-07 | 1.51011196820148E-08 |
| 10.0 | 0.95 |   66.4186136972   |   66.4186137275   | -3.03000007306764E-08 | 4.56197427651685E-10 |
| 20.0 | 0.95 |   209.675348831   |   209.675349353   | -5.21999993452482E-07 |  2.4895630080657E-09 |
| 40.0 | 0.95 |   592.161241751   |    592.16124833   | -6.57900000078371E-06 | 1.11101495063003E-08 |

</details>


### 8.2 Table 13.2 of Radiative Heat Transfer (4th Edition, 2021) [[2]](#2)

```bash
./build/replicate_table_13_2
```

This compares directly calculated values with the published rounded values of $\Psi$ for several $\tau_2$ and $R_1/R_2$. These values are used only as a literature-level replication check.

> [!Note]
> The difference between `Options::quick()` and `Options::highAccuracy()` is small over the tested parameter range. For most optically thin and intermediate cases, the relative difference is on the order of $10^{-8}$ or smaller. Larger differences occur for some optically thick configurations, with the maximum relative difference in the cases considered being approximately $5.5 \times 10^{-5}$. `Options::highAccuracy()` is recommended when $\Psi$ is used as a reference quantity.


<details>
<summary>Click to view replication table</summary>

- Machine: `g++ 13.3.0`, `Linux Mint 22.2 Cinnamon`, `AMD Ryzen 9 9950X`
- Options: `Options::highAccuracy()`

|$\tau_2$|$R_1 / R_2$|$\Psi_{\mathrm{ref}}$|$\Psi_{\mathrm{calc}}$|$(\Psi_{\mathrm{calc}} - \Psi_{\mathrm{ref}}) \times 100\%$|
|:--:|:-:|:----:|:------------:|:--------:|
| 0.0|0.1|1.0000|1.000000000000| 0.000000%|
| 0.0|0.5|1.0000|1.000000000000| 0.000000%|
| 0.0|0.9|1.0000|1.000000000000| 0.000000%|
| 0.1|0.1|0.9970|0.996902801398|-0.009720%|
| 0.1|0.5|0.9900|0.989836716513|-0.016328%|
| 0.1|0.9|0.9946|0.994515722593|-0.008428%|
| 0.5|0.1|0.9844|0.984247846375|-0.015215%|
| 0.5|0.5|0.9488|0.948762815947|-0.003718%|
| 0.5|0.9|0.9728|0.972699428363|-0.010057%|
| 1.0|0.1|0.9680|0.967920414113|-0.007959%|
| 1.0|0.5|0.8976|0.897572542482|-0.002746%|
| 1.0|0.9|0.9459|0.945867591262|-0.003241%|
| 2.0|0.5|0.8006|0.800583567287|-0.001643%|
| 2.0|0.9|0.8944|0.894405412486| 0.000541%|
| 5.0|0.1|0.8316|0.831956045598| 0.035605%|
| 5.0|0.5|0.5797|0.579781427699| 0.008143%|
| 5.0|0.9|0.7625|0.762436106472|-0.006389%|
|10.0|0.1|0.6839|0.684239819725| 0.033982%|
|10.0|0.5|0.3834|0.383415741166| 0.001574%|
|10.0|0.9|0.6077|0.607624085868|-0.007591%|
|20.0|0.5|0.2250|0.224711532608|-0.028847%|
|20.0|0.9|0.4312|0.431172802498|-0.002720%|

</details>


<details>
<summary>Click to view the difference between <code>Options::quick()</code> and <code>Options::highAccuracy()</code> modes</summary>

|$\tau_2$|$R_1 / R_2$|$\Psi_{\mathrm{quick}}$|$\Psi_{\mathrm{high}}$|$\Delta \Psi = \Psi_{\mathrm{quick}}-\Psi_{\mathrm{high}}$|$\|\Delta \Psi\|/\Psi_{\mathrm{high}}$|
|:--:|:-:|:------------:|:------------:|:-----------:|:----------:|
| 0.0|0.1|1.000000000000|1.000000000000| 0.000000E+00|0.000000E+00|
| 0.0|0.5|1.000000000000|1.000000000000| 0.000000E+00|0.000000E+00|
| 0.0|0.9|1.000000000000|1.000000000000| 0.000000E+00|0.000000E+00|
| 0.1|0.1|0.996902798938|0.996902801398|-2.460000E-09|2.467643E-09|
| 0.1|0.5|0.989836722074|0.989836716513| 5.561000E-09|5.618098E-09|
| 0.1|0.9|0.994515722774|0.994515722593| 1.810000E-10|1.819981E-10|
| 0.5|0.1|0.984247834739|0.984247846375|-1.163600E-08|1.182223E-08|
| 0.5|0.5|0.948762814402|0.948762815947|-1.545000E-09|1.628436E-09|
| 0.5|0.9|0.972699429652|0.972699428363| 1.289000E-09|1.325178E-09|
| 1.0|0.1|0.967920392797|0.967920414113|-2.131600E-08|2.202247E-08|
| 1.0|0.5|0.897572539122|0.897572542482|-3.360000E-09|3.743430E-09|
| 1.0|0.9|0.945867594834|0.945867591262| 3.572000E-09|3.776427E-09|
| 2.0|0.5|0.800583558652|0.800583567287|-8.635000E-09|1.078588E-08|
| 2.0|0.9|0.894405412291|0.894405412486|-1.950000E-10|2.180220E-10|
| 5.0|0.1|0.831956285406|0.831956045598| 2.398080E-07|2.882460E-07|
| 5.0|0.5|0.579781383670|0.579781427699|-4.402900E-08|7.594069E-08|
| 5.0|0.9|0.762436105880|0.762436106472|-5.920000E-10|7.764585E-10|
|10.0|0.1|0.684253121740|0.684239819725| 1.330201E-05|1.944057E-05|
|10.0|0.5|0.383415841410|0.383415741166| 1.002440E-07|2.614499E-07|
|10.0|0.9|0.607624083892|0.607624085868|-1.976000E-09|3.252011E-09|
|20.0|0.5|0.224723997087|0.224711532608| 1.246448E-05|5.546880E-05|
|20.0|0.9|0.431172796168|0.431172802498|-6.330000E-09|1.468089E-08|

</details>


### 8.3 Self-Convergence

```bash
./build/test_self_convergence
```

This checks representative optically thin, intermediate, and thick cases without using published values as references. It is intentionally slower than the literature-replication tests.


## References

<a id="1">[1]</a> [Viskanta, R., & Crosbie, A. L. (1967). Radiative transfer through a spherical shell of an absorbing-emitting gray medium. *Journal of Quantitative Spectroscopy and Radiative Transfer*, 7(6), 871-889.](https://doi.org/10.1016/0022-4073(67)90004-0)

<a id="2">[2]</a> [Modest, M. F., & Mazumder, S. (2021). *Radiative heat transfer* (4th ed.). Academic Press.](https://www.sciencedirect.com/book/monograph/9780323984065/radiative-heat-transfer)

---
