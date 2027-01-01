# CFVTool C++ Finite Volume Toolbox

CFVTool is a C++ port of the MATLAB [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool) finite-volume toolbox for convection-diffusion PDEs.

## Build

1. Extract Eigen: unzip `3rdParty/eigen-5.0.0.zip` into `3rdParty/eigen-5.0.0/`
2. Configure and build:

```bash
cmake -B build -S .
cmake --build build --config Release
ctest --test-dir build -C Release
```

This builds the optimized Release version. For debugging, configure with `-DCMAKE_BUILD_TYPE=Debug` or, with Visual Studio, use `--config Debug`. That version also checks array indices, but the solver is much slower.

## Running tests

The Google Test suite is built by default (toggle with `-DCFVTOOL_BUILD_TESTS=OFF`).

```bash
# Build + run the whole Google Test suite in one step:
cmake --build build --target run_tests

# Or run via ctest directly:
ctest --test-dir build                 # everything (unit tests + example smoke tests)
ctest --test-dir build -L unit         # only the Google Test (unit) suite
ctest --test-dir build -C Release -L unit   # multi-config generators (MSVC)
```

## Dependencies

- CMake 3.14+
- C++17 compiler
- Eigen 5.0.0 (bundled zip)
- **Optional:** Qt 6.8+ with the **Graphs** module (`-DCFVTOOL_ENABLE_QT_GRAPHS=ON`); this option needs CMake 3.25+
- **Optional:** Intel oneMKL for the multi-threaded direct solver, see [Faster linear solvers](#faster-linear-solvers-optional)
- **Optional, no extra dependency:** steam tables and CO2, brine and nitrogen properties (`-DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON`), see [Fluid properties](#fluid-properties-optional)

## Faster linear solvers (optional)

Solving the linear system takes most of the time of an implicit simulation. The default solver is direct (LU). For large 3D meshes, choose the iterative solver; this needs no build option:

```cpp
SolverOptions options;
options.solver = LinearSolver::Iterative;
auto phi = solvePDE(mesh, M, RHS, options);
```

Two CMake options use several processor cores:

| Option | Effect | Requires |
|--------|--------|----------|
| `-DCFVTOOL_ENABLE_MKL=ON` | The direct solver is PARDISO, which is multi-threaded | [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html) |
| `-DCFVTOOL_ENABLE_OPENMP=ON` | The iterative solver multiplies matrices on several threads | Compiler with OpenMP |

See [Solvers and End-to-End Pipeline](docs/solvers_and_pipeline.md#choosing-a-solver) for timings and advice.

## Qt Graphs visualization (optional)

Interactive line plots (1D) and 3D surface plots (2D) use [Qt Graphs](https://doc.qt.io/qt-6/qtgraphs-index.html). Disabled by default.

```bash
cmake -B build -S . -DCFVTOOL_ENABLE_QT_GRAPHS=ON -DCMAKE_PREFIX_PATH="C:/Qt/6.12.1/msvc2022_64"
cmake --build build --config Release
```

Link your target against `CFVToolQtGraphs` and call:

```cpp
#include "visualization/qt/QtGraphsViewer.hpp"
CFVTool::showScalarFieldQt(mesh, phi, "My field");
```

**Examples / tests** (when Qt Graphs is enabled):

```bash
ctest --test-dir build -C Release -R QtGraphs    # GTest smoke test (offscreen)
ctest --test-dir build -C Release -R qt_graphs  # example headless checks
set CFVTOOL_QT_SHOW=1
build\Examples\Release\qt_graphs_diffusion_1d.exe   # open interactive window
```

| `QtPlotStyle` | Use |
|---------------|-----|
| `Auto` | Line plot if 1D, else 3D surface of $\phi(x,y)$ |
| `Line1D` | Line plot |
| `Surface2D` | 3D surface; for a 3D mesh, of its middle layer |

VTK file export (`exportVtu`) works with or without this option.

## Documentation

CFVTool ships **book-style Doxygen documentation** with finite-volume theory, stencil formulas, and a guided tour of every module in `src/`.

**Requirements:** [Doxygen](https://www.doxygen.nl/) on your `PATH`.

```bash
cmake --build build --target doc
```

Open `build/Doxygen/html/index.html`. Start at the **main page** table of contents:

| Part | Topics |
|------|--------|
| Theory | Control volumes, mesh indexing, fields, boundary conditions |
| Discretization | Diffusion/convection/transient formulas, sparse assembly |
| Practice | Diffusion tutorial, VTK export, source code map |

API reference pages are generated from `src/**/*.hpp` with `@defgroup` modules (`cfvtool_mesh`, `cfvtool_discretization`, …).

## Visualization

Examples write VTK XML (`.vtu`) files to `output/`. Open them in [ParaView](https://www.paraview.org/).

## MATLAB reference

The original MATLAB implementation lives in `matlab/`. C++ examples in `Examples/` mirror the MATLAB examples.

### Example conversion status

| MATLAB folder | Converted to C++ | Notes |
|---------------|------------------|-------|
| `Examples/Tutorial/` | Yes | Diffusion (1D/2D/3D), convection-diffusion, TVD, Poisson, wave, radial/spherical, etc. They solve the same problems as the MATLAB scripts; most are checked against an exact solution. |
| `Examples/Validation/` | Yes | `heat_transfer_1d` runs the Dirichlet and Neumann cases and validates against the analytical `erf` solutions. |
| `Examples/External/Diffusion1DSpherical` | Yes | `diffusion_1d_spherical_transient` — transient spherical diffusion with a mass-conservation check. |
| `Examples/External/SteadyLidDrivenCavity` | Yes | `lid_driven_cavity` — SIMPLE with Rhie-Chow interpolation, checked against Ghia et al. at Re = 100. `channel_flow` — the Couette and Poiseuille test cases, checked against the exact profiles. |
| `Examples/External/PhaseChangeEnthalpyMethod` | Yes | `phase_change_enthalpy` — all three cases; the Stefan problem is checked against the exact interface position. |
| `Examples/External/InjectionHClCoreFloodProblem` | Yes | `acidizing_core_flood` — wormhole growth up to breakthrough. |
| `Examples/Advanced/BL*coupled*`, `BL_capillary`, `BL_cap_imb` | Yes | `two_phase_implicit` — eight waterflood and capillary cases; the 1D case is checked against the exact Buckley-Leverett solution. |
| `Examples/Advanced/*impes*`, `BL_cyl_imbibe*` | Yes | `two_phase_impes` — six cases, each compared with the implicit method. |
| `Examples/Advanced/BL2Dcoupled_frac*` | Yes | `fractured_reservoir` — two waterfloods and a single-phase injection. |
| `Examples/Advanced/BL1Dcoupled_lowsal` | Yes | `low_salinity_1d` — waterflood with a wettability-changing ion. |
| `Examples/Advanced/pc_chalk`, `pc_sw_data` | Yes | `capillary_pressure_fit` — interpolation and fits of measured capillary pressure. |
| `Examples/Advanced/coupled_domains` | Yes | `coupled_domains` — includes a working version of the coupled solution. |

The comments at the top of the sources in `Examples/` say where they differ from the MATLAB scripts.

### Fluid properties (optional)

The functions of `matlab/PhysicalProperties/` are also converted. The finite-volume library does not need them, so they are disabled by default:

```bash
cmake -B build -S . -DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON
```

`cfvtool.h` does not include their headers. The functions take single numbers; use `celleval` to apply them to fields.

| Header | Content | Units |
|--------|---------|-------|
| `physics/SteamTables.hpp` | Water and steam (IAPWS-IF97): volume, enthalpy, heat capacity, viscosity, conductivity, saturation line and derivatives | MPa, K, kJ/kg |
| `physics/FluidProperties.hpp` | CO2 density and enthalpy, CO2 solubility, density and viscosity of water and brine with CO2, nitrogen density and viscosity | Pa, K, J/mol |

```cpp
#include "cfvtool.h"
#include "physics/FluidProperties.hpp"
#include "physics/SteamTables.hpp"

CellVariable rho_gas = 0.04401 * celleval(CO2GasDensity, T, p);               // kg/m^3
CellVariable mu_water = celleval(IF97::mu_pT, 1e-6 * p, T);                   // Pa.s
```

A few results differ from MATLAB because of errors there (nitrogen and brine density, some derivatives of the steam tables, liquid CO2). The headers list them. The steam tables are translated from [IAPWS_IF97](https://github.com/mikofski/IAPWS_IF97) by Mark Mikofski under the BSD licence, which is reproduced in `src/physics/SteamTables.cpp`.
