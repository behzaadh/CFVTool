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
- **Optional:** Intel oneMKL for multi-threaded solvers, see [Faster linear solvers](#faster-linear-solvers-optional)
- **Optional:** [pybind11](https://github.com/pybind/pybind11) for the Python interface or MATLAB R2018a+ for the MATLAB interface, see [Python and MATLAB](#python-and-matlab-optional)
- **Optional, no extra dependency:** steam tables and CO2, brine and nitrogen properties (`-DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON`), see [Fluid properties](#fluid-properties-optional)

## Faster linear solvers (optional)

Solving the linear system takes most of the time of an implicit simulation. The default solver is direct (LU). For large meshes, try the iterative solver; this needs no build option:

```cpp
SolverOptions options;
options.solver = LinearSolver::Iterative;
auto phi = solvePDE(mesh, M, RHS, options);
```

Two CMake options use several processor cores:

| Option | Effect | Requires |
|--------|--------|----------|
| `-DCFVTOOL_ENABLE_MKL=ON` | The direct solver is PARDISO, and the iterative solver FGMRES is available; both are multi-threaded | [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html) |
| `-DCFVTOOL_ENABLE_OPENMP=ON` | The iterative solver multiplies matrices on several threads | Compiler with OpenMP |

With both options off, every solver runs on one thread. `setSolverThreads(8)` sets the number of threads.

### Performance

Time for a complete acidizing simulation on a mesh of 500 x 125 cells:

| Solver | Time |
|--------|------|
| Eigen SparseLU, direct (default) | 18.7 min |
| Eigen BiCGSTAB, iterative, 1 thread | 7.8 min |
| MKL PARDISO, direct, 1 thread | 11.2 min |
| MKL PARDISO, direct, 8 threads | 5.0 min |

The folder [profiling](profiling/README.md) has the figure, all solvers on 1 to 16 threads, their settings, and the programs to repeat the measurement on your computer.

See [Solvers and End-to-End Pipeline](docs/solvers_and_pipeline.md#choosing-a-solver) for advice.

## Python and MATLAB (optional)

The library can be called from Python and from MATLAB. Functions have the same names as in C++, and fields support arithmetic such as `2 * phi + 1`.

### Python

```bash
pip install numpy scipy pybind11
cmake -B build -S . -DCFVTOOL_BUILD_PYTHON=ON -Dpybind11_DIR="$(python -m pybind11 --cmakedir)"
cmake --build build --config Release
```

Instead of installing pybind11, you can extract its source to `3rdParty/pybind11`. Then `pybind11_DIR` is not needed. If you have several versions of Python, choose one with `-DPython_EXECUTABLE=...`.

Add `build/python` to `PYTHONPATH`:

```python
import cfvtool4py as cfv

mesh = cfv.createMesh2D(50, 50, 1.0, 1.0)
bc = cfv.createBC(mesh)
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1      # a dphi/dx + b phi = c
bc.right.a, bc.right.b, bc.right.c = 0, 1, 0
M_bc, rhs = cfv.boundaryCondition(bc)
M = M_bc - cfv.diffusionTerm(cfv.createFaceVariable(mesh, 1.0))
phi = cfv.solvePDE(mesh, M, rhs, cfv.SolverOptions(solver=cfv.LinearSolver.Iterative))
print(phi.interior)                            # NumPy array of 50 x 50 values
```

Matrices are SciPy sparse matrices. `help(cfv.SolverOptions)` lists the options of the solver. A complete script is `interfaces/python/example.py`.

### MATLAB

```bash
cmake -B build -S . -DCFVTOOL_BUILD_MATLAB=ON
cmake --build build --config Release
```

If you have several versions of MATLAB, choose one with `-DMatlab_ROOT_DIR="C:/Program Files/MATLAB/R2026a"`.

The functions are in the package `cfvtool`, so they can be used next to the original MATLAB toolbox:

```matlab
addpath build/matlab
import cfvtool.*

mesh = createMesh2D(50, 50, 1, 1);
BC = createBC(mesh);
BC.left.a(:) = 0;  BC.left.b(:) = 1;  BC.left.c(:) = 1;   % a*dphi/dx + b*phi = c
BC.right.a(:) = 0; BC.right.b(:) = 1; BC.right.c(:) = 0;
[Mbc, RHS] = boundaryCondition(BC);
M = Mbc - diffusionTerm(createFaceVariable(mesh, 1));
phi = solvePDE(mesh, M, RHS, 'solver', 'iterative');
surf(interiorValues(phi))
```

`help cfvtool.solvePDE` lists the options of the solver. A complete script is `interfaces/matlab/example.m`. The fluid properties are available in Python (with `CFVTOOL_ENABLE_FLUID_PROPERTIES`), but not in MATLAB.

With `CFVTOOL_ENABLE_MKL`, Python finds the DLLs of MKL by itself. MATLAB needs their folders on the `PATH` when it starts; CMake prints the folders.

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
