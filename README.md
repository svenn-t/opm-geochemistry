# opm-geochemistry
Geochemical module tailored to porous media applications.

The module calculates how the composition of the water in a porous rock changes as it reacts with minerals, surfaces and
gas. It can be used for pure equilibrium calculations, for 1D reactive transport, e.g., core floods, and for
reservoir simulations when coupled to the [OPM Flow](https://opm-project.org/) simulator.

The geochemistry solver includes:
- Speciation of aqueous solutions, including pH and charge balance
- Precipitation and dissolution of minerals, at equilibrium or with reaction rates
- Ion exchange
- Surface complexation
- Equilibrium with a gas phase

Equilibrium constants are calculated at the given temperature and pressure from a
[thermodynamic database](#database), which can be extended with user-defined species.

## Build instructions
The module can be built in two ways:

- [OPM Flow](#opm-flow): builds the OPM Flow simulators with geochemistry, and `GeoChemX`. Requires the OPM modules.
- [GeoChemX](#geochemx): builds only the standalone solvers. Does not require any OPM modules.

Both need CMake 3.23 or newer. Small third-party libraries (e.g., cereal and nlohmann_json) are downloaded by CMake if
they are not found on the system.

### OPM Flow
This build requires a C++20 compiler and the following OPM modules:

- [opm-common](https://github.com/OPM/opm-common)
- [opm-grid](https://github.com/OPM/opm-grid)
- [opm-simulators](https://github.com/OPM/opm-simulators)

First, install the [OPM prerequisites](https://opm-project.org/?page_id=239) and
[build the OPM modules from source](https://opm-project.org/?page_id=231), in the order listed above. Then, from the
`opm-geochemistry` folder, run:
```shell
mkdir build
cd build
cmake ..
make
```

CMake finds the OPM modules automatically if they are located next to `opm-geochemistry` and use the same build folder
name. Otherwise, give the paths to their build folders with `-DCMAKE_PREFIX_PATH="<path1>;<path2>;<path3>"`.

The simulators `flow_onephase_geochemistry` and `flow_blackoil_geochemistry` are located in `build/bin/`, and `GeoChemX`
in `build/`.

### GeoChemX
This build requires a C++17 compiler. From the `opm-geochemistry` folder, run:
```shell
mkdir build-standalone
cd build-standalone
cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_STANDALONE=ON -DENABLE_OPM_INTEGRATION=OFF ..
make
```

`GeoChemX` is located in `build-standalone/`.

On Windows, `BUILD_STANDALONE=ON` and `ENABLE_OPM_INTEGRATION=OFF` are the default settings.

Optionally, the `TRANSPORT` solver can write time series to [NetCDF](https://www.unidata.ucar.edu/software/netcdf/)
files, which can be read using, e.g., the [xarray](https://docs.xarray.dev/en/stable/) Python package. This requires the
NetCDF C++ library, which is only used in the standalone build. Turn on the output with `WriteNetCDF` in the input file.

## Usage
The examples below assume that the folders with the executables are in your `PATH`. Otherwise, give the full path to the
executable, e.g., `build/bin/flow_onephase_geochemistry`.

### Running OPM Flow
Two OPM Flow simulators are coupled to the geochemistry solver:

- `flow_onephase_geochemistry`: single-phase water flow
- `flow_blackoil_geochemistry`: black-oil flow

In each time step, the flow equations are solved first. Then, the species are transported with the water phase, and the
geochemical equilibrium is calculated in each grid cell.

Example of usage:
```shell
flow_onephase_geochemistry --enable-opm-rst-file=true <deck>.DATA
```
Here, `--enable-opm-rst-file=true` is needed to write the geochemistry results for visualization. The solver for the
species transport is selected with `--geochemistry-transport-solver`:

- `reorder` (default): implicit, solved cell by cell in the order of the flow
- `istl`: implicit, solved with a linear solver from Dune-ISTL
- `explicit`: explicit, with substeps to keep the time steps stable

See the [tutorials section](#tutorials) for how to set up the decks, and for complete examples.

### Running GeoChemX
The executable `GeoChemX` has three sub-programs:

- `EQSOLVER`: geochemical equilibrium solver
- `TRANSPORT`: 1D reactive transport solver
- `THERMOTABLE`: prints tables of thermodynamic properties

All sub-programs require an input file as the only command-line argument. Example of usage:
```shell
GeoChemX EQSOLVER <input-file>
GeoChemX TRANSPORT <input-file>
GeoChemX THERMOTABLE <input-file>
```

See the [tutorials section](#tutorials) for examples.

## Python
A Python wrapper for `GeoChemX` can be found in [pyGeoChem](pyGeoChem). Follow this [README](pyGeoChem/README.md) to
install. Note that `GeoChemX` must be installed separately using the [build instructions](#build-instructions) before
using `pyGeoChem`.

An experimental Python binding to `EQSOLVER` using [pybind11](https://pybind11.readthedocs.io/en/stable/) is located
[here](python).

## Tutorials
Tutorials can be found here:
- [HTML version](https://opm.github.io/opm-geochemistry/)
- [Notebook/Markdown version](./docs/tutorials/README.md)

## Database
The thermodynamic database that is used in this module is the `slop07.dat` database [[1]](#1), which is distributed
under the [CC BY 4.0](database/LICENSE_slop07.txt) license.

## Code documentation
To build the in-code documentation, [Doxygen](https://www.doxygen.nl/index.html) must be installed. Build the
documentation with `make doc`, which is only available in the [OPM Flow build](#opm-flow). In the build folder, the
HTML documentation will be located at `doc/doxygen`.

## Tests
Unit tests for the core geochemistry code are located in [tests/tests_using_catch2](./tests/tests_using_catch2/), and
use [Catch2 v2](https://github.com/catchorg/Catch2) and [ApprovalTests](https://approvaltests.com/). The tests are
enabled by default, and can be disabled with the CMake option `BUILD_TESTING=OFF`. To build and run the tests with
[CTest](https://cmake.org/cmake/help/book/mastering-cmake/chapter/Testing%20With%20CMake%20and%20CTest.html), run the
following from the build folder:
```shell
make catch2_tests
ctest -R run_catch2_tests
```
Alternatively, run the `catch2_tests` executable directly from the `bin/catch2_run_dir/` folder:
```shell
cd bin/catch2_run_dir
../../tests/tests_using_catch2/catch2_tests
```

## Papers using `GeoChemX`
- A. Hiorth, L. Cathles and M. Madland. The Impact of Pore Water Chemistry on Carbonate Surface Charge and Oil
  Wettability, Transport in Porous Media, 85, pp. 1-21, 2010,
  [10.1007/s11242-010-9543-6](https://doi.org/10.1007/s11242-010-9543-6).
- A. Hiorth, E. Jettestuen, L. Cathles and M. Madland. Precipitation, Dissolution, and Ion Exchange Processes Coupled
  With a Lattice Boltzmann Advection Diffusion Solver, Geochimica et Cosmochimica Acta, 104, pp. 99-110, 2013,
  [10.1016/j.gca.2012.11.019](https://doi.org/10.1016/j.gca.2012.11.019).
- F. Feldmann, O. Nodland, J. Sagen, B. Antonsen, T. Sira, J. L. Vinningland, R. Moe and A. Hiorth. IORSim: a
  Mathematical Workflow for Field-Scale Geochemistry Simulations in Porous Media, Transport in Porous Media, 151(9), pp.
  1781-1809, 2024, [10.1007/s11242-024-02094-9](https://doi.org/10.1007/s11242-024-02094-9).
- O. Nodland and A. Hiorth. A New Formulation of the Surface Charge/surface Potential Relationship in Electrolytes With
  Valence Less Than Three, Computational Geosciences, 28(2), pp. 289-304, 2024,
  [10.1007/s10596-023-10239-w](https://doi.org/10.1007/s10596-023-10239-w).

## License
The core geochemistry code is distributed under the MIT license, see [MIT LICENSE](LICENSE.MIT). OPM interface code is
distributed under the GPL version 3+ license, see [GPLv3+ LICENSE](LICENSE.GPL-V.3).

## Contributors
The core geochemistry solver was developed by:

- [Aksel Hiorth](https://github.com/ahiorth/)
- [Oddbjørn Nødland](https://github.com/onoedland/)
- [Espen Jettestuen](https://github.com/eje74)

## References
<a id="1">[1]</a>
GEOPIG. (2019). GEOPIG slop files [Data set]. Zenodo.
[10.5281/zenodo.2630819](https://doi.org/10.5281/zenodo.2630820)
