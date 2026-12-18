<h1 align="center"><tt>fvDOMExt</tt></h1>

![](https://flat.badgen.net/badge/OpenFOAM/v2312/blue?icon=&)


## Overview

**`fvDOMExt`** is an unofficial add-on to the `fvDOM` thermal radiation library in OpenFOAM. It adds the FT$_n$ angular discretization scheme introduced by Kim and Huh [[1]](#1), and includes the `fvDOMBenchmarkFoam` solver used for the parallel-plates and concentric-sphere verification cases in the manuscript.

**Features**

+ **FT$_n$ angles for 3D fvDOM**: selected when `nPhi` is **unset or negative** (`nPhi < 0`).
+ **Sensible default**: if `nPhi` is not present in `radiationProperties`, it defaults to **-1**, so FT$_n$ is used automatically.
+ **Ray counts**:
  + Uniform subdivision: `nRay = 4*nPhi*nTheta`
  + FT$_n$: `nRay = nTheta*(nTheta+2)`
+ **Constraint**: FT$_n$ requires `nTheta` to be **even** (the code will exit otherwise).


## Package Structure

### `fvDOM` Library

This package provides an extended `fvDOM` implementation with an additional angular discretization option:

+ **Uniform subdivision angles** (scheme in the official release)
+ **FT$_n$ angles** (selected when `nPhi` is unset or negative)

Key points:

* FT$_n$ is used when `nPhi < 0` or `nPhi` is not specified.
* FT$_n$ requires `nTheta` to be even.

To select FT$_n$ angles, in `${CASE}/constant/radiationProperties`,

```c++
fvDOMCoeffs
{
    nPhi    -1;   // optional; if unset, FTn is selected
    nTheta  6;    // must be even for FTn
}
```

### `fvDOMBenchmarkFoam` Solver

**`fvDOMBenchmarkFoam`** is a verification solver for canonical fvDOM radiative-transfer benchmarks. The supported benchmark types are parallel isothermal plates and concentric isothermal spheres.

```shell
Usage: fvDOMBenchmarkFoam [OPTIONS]
Options:
  -case <dir>       Case directory (instead of current directory)
  -decomposeParDict <file>
                    Alternative decomposePar dictionary file
  -dry-run          Check case set-up only using a single time step
  -dry-run-write    Check case set-up and write only using a single time step
  -parallel         Run in parallel
  -postProcess      Execute functionObjects only
  -writeSolidAngles
                    Write solid-angle geometries
  -doc              Display documentation in browser
  -help             Display short help and exit
  -help-full        Display full help and exit

fvDOMBenchmarkFoam is a verification solver for canonical fvDOM
radiative-transfer benchmarks. The supported benchmark types are parallel
isothermal plates and concentric isothermal spheres.
```

---


## Build `fvDOMExt`

> [!IMPORTANT]
> The installation of `fvDOMExt` modifies the existing OpenFOAM `fvDOM` implementation and rebuilds the radiation library. Users must have write permissions to the OpenFOAM source and library directories.
>
> The original `fvDOM` source files are backed up automatically during installation and can be restored by running `./Allwclean`. Using a dedicated OpenFOAM installation is recommended to avoid affecting other applications or users.


### Compatibility

The source code of `fvDOMExt` is developed and maintained for [`OpenFOAM v2312`](https://www.openfoam.com/news/main-news/openfoam-v2312).


### Before Starting

* Make sure that [`OpenFOAM v2312`](https://develop.openfoam.com/Development/openfoam/blob/develop/doc/Build.md) has been compiled successfully on the target machine.
* Place this repository under:

  ```bash
  $WM_PROJECT_USER_DIR/modules
  ```

  The provided build scripts (`makefvDOM` and `makefvDOMBenchmarkFoam`) will check this path.

> [!CAUTION]
> When downloading a source archive from the **Assets** section of a GitHub release, rename the extracted directory to `fvDOMExt` by removing the version suffix before installation.
>
> The build scripts require the following exact directory path:
>
> ```bash
> $WM_PROJECT_USER_DIR/modules/fvDOMExt
> ```


### Building

From the `fvDOMExt` top-level directory (`$WM_PROJECT_USER_DIR/modules/fvDOMExt`):

```bash
chmod +x Allwmake
```

Build the library and solver:

```bash
./Allwmake
```


### Cleaning

To clean the benchmark solver and restore the original OpenFOAM `fvDOM` implementation:

```bash
./Allwclean
```


## Tutorials

The tutorial cases include:
```bash
tutorials/
├── parallelPlates/
│   ├── FTn/
│   └── uniformSubdivision/
└── concentricSpheres/
    ├── FTn/
    └── uniformSubdivision/
```

Each tutorial contains:

- `Allrun` for serial execution,
- `Allrun.parallel` for parallel execution, and
- `Allclean` for removing generated files.

For example,

```bash
cd tutorials/parallelPlates/FTn
./Allrun
```

or

```bash
cd tutorials/parallelPlates/FTn
./Allrun.parallel
```


## Change Log

### Initial Release (2026)

- Integration of the FT$_n$ angular discretization into OpenFOAM v2312 `fvDOM`.
- Inclusion of the `fvDOMBenchmarkFoam` verification solver and tutorial cases.


## Contributors

- Software development: Dezhi Dai.
- Associated manuscript: Dezhi Dai, Haomin Yuan, Adrian Tentner, and Dillon Shaver.


## License

Copyright (C) 2026 UChicago Argonne, LLC

`fvDOMExt` is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
details.

You should have received a copy of the GNU General Public License along with
this program. See [LICENSE](LICENSE) or <https://www.gnu.org/licenses/>.

Original OpenFOAM copyright and license notices are retained. The bundled
`ViskantaPsi` component is part of `fvDOMBenchmarkFoam` and is distributed
under the same GPL-3.0-or-later license as `fvDOMExt`.


## Acknowledgment

This work was conducted at Argonne National Laboratory and supported by the
U.S. Department of Energy, Office of Nuclear Energy, through the Advanced
Reactor Demonstration Program (ARDP), under Contract DE-AC02-06CH11357.


## References

<a id="1">[1]</a> [Kim, Seung Hyun, and Kang Y. Huh. "A new angular discretization scheme of the finite volume method for 3-D radiative heat transfer in absorbing, emitting and anisotropically scattering media." International Journal of Heat and Mass Transfer 43, no. 7 (2000): 1233-1242.](https://doi.org/10.1016/S0017-9310(99)00211-2)


---