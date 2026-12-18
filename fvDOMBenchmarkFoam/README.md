<h1 align="center"><tt>fvDOMBenchmarkFoam</tt></h1>

![](https://flat.badgen.net/badge/OpenFOAM/v2312/blue?icon=&)


## Overview

**`fvDOMBenchmarkFoam`** is a verification solver for the OpenFOAM `fvDOM`
radiation model.  It supports two analytical benchmark problems used in the
FT$n$ angular-discretization assessment:
- parallel isothermal plates;
- concentric isothermal spheres.

The benchmark is selected in `constant/benchmarkProperties`.

> [!IMPORTANT] <code>constant/benchmarkProperties</code>
> ```c++
> benchmarkType parallelPlates; // parallelPlates or concentricSpheres
>
> parallelPlatesCoeffs
> {
>     // plateOrigin is any point on the xi = 0 plate.
>     // plateNormal points from the xi = 0 plate toward the xi = L plate.
>     plateOrigin         (0 0 0);
>     plateNormal         (1 0 0);
>     separation          1.0;
>
>     wallTemperature     1000;
>     mediumTemperature   500;
>     wallEmissivity      0.5;
> }
>
> concentricSpheresCoeffs
> {
>     centre              (0 0 0);
>     innerRadius         0.25;
>     outerRadius         0.50;
>
>     innerTemperature    2000;
>     outerTemperature    400;
>     innerEmissivity     0.1;
>     outerEmissivity     0.9;
> }
> ```


> [!Tip] <code>fvDOMBenchmarkFoam -help</code>
> ```test
> Usage: fvDOMBenchmarkFoam [OPTIONS]
> Options:
>   -case <dir>       Case directory (instead of current directory)
>   -decomposeParDict <file>
>                     Alternative decomposePar dictionary file
>   -dry-run          Check case set-up only using a single time step
>   -dry-run-write    Check case set-up and write only using a single time step
>   -parallel         Run in parallel
>   -postProcess      Execute functionObjects only
>   -writeSolidAngles
>                     Write solid-angle geometries
>   -doc              Display documentation in browser
>   -help             Display short help and exit
>   -help-full        Display full help and exit
>
> fvDOMBenchmarkFoam is a verification solver for canonical fvDOM
> radiative-transfer benchmarks. The supported benchmark types are parallel
> isothermal plates and concentric isothermal spheres.
>
> Using: OpenFOAM-v2312 (2312) - visit www.openfoam.com
> Build: _1d8f0d55f7-20231221
> Arch:  LSB;label=32;scalar=64
> ```




## Parallel plates

Set

```c++
benchmarkType parallelPlates;
```

and provide `parallelPlatesCoeffs`.  The plate normal can be aligned with any
coordinate direction.  For the orientation study, use `(1 0 0)`, `(0 1 0)`,
and `(0 0 1)` while keeping the physical problem unchanged. `plateOrigin`
is a point on the first plate and `plateNormal` points toward the second
plate.

The solver evaluates

- `tau`: optical coordinate;
- `qrDag`: numerical dimensionless heat flux;
- `qrDagExt`: analytical dimensionless heat flux;
- `qrDivDag`: numerical dimensionless heat-flux gradient;
- `qrDivDagExt`: analytical dimensionless heat-flux gradient;
- `qrDagError` and `qrDivDagError`: signed normalized local errors.

The medium temperature is held at `mediumTemperature`; wall temperatures are
still supplied through the case `T` boundary conditions and should match
`wallTemperature` in `benchmarkProperties`.


## Concentric spheres

Set

```text
benchmarkType concentricSpheres;
```

and provide `concentricSpheresCoeffs`.  The medium temperature is updated from
radiative equilibrium, `G = 4 sigma T^4`.

The nondimensional Viskanta-Crosbie flux function $\Psi$ is evaluated at run
time using the bundled ViskantaPsi library from the optical coordinates
$\tau_1=\kappa R_1$ and $\tau_2=\kappa R_2$. No tabulated interpolation is used.


## Error measures

The solver prints the relative errors used in Section 3.3:

```text
e_2(f)   = sqrt(sum((f_num-f_ref)^2 V)/sum(f_ref^2 V))
e_inf(f) = max(|f_num-f_ref|)/max(|f_ref|)
```

The local signed error field is

```text
e_i(f) = (f_num-f_ref)/max(|f_ref|).
```


## Optional solid-angle output

```bash
fvDOMBenchmarkFoam -writeSolidAngles
```


## Build

```bash
wmake
```

The source is intended for OpenFOAM v2312.
