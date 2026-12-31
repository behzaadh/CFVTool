# CFVTool C++ Finite Volume Toolbox

CFVTool is a C++ port of the MATLAB [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool) finite-volume toolbox for convection-diffusion PDEs.

## Build

1. Extract Eigen: unzip `3rdParty/eigen-5.0.0.zip` into `3rdParty/eigen-5.0.0/`
2. Configure and build:

```bash
cmake -B build -S .
cmake --build build
ctest --test-dir build
```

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

## Qt Graphs visualization (optional)

Interactive line plots (1D) and surface maps (2D) use [Qt Graphs](https://doc.qt.io/qt-6/qtgraphs-index.html). Disabled by default.

```bash
cmake -B build -S . -DCFVTOOL_ENABLE_QT_GRAPHS=ON -DCMAKE_PREFIX_PATH="C:/Qt/6.8.0/msvc2022_64"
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
| `Auto` | Line plot if 1D, else 3D surface of \(\phi(x,y)\) |
| `Line1D` | Force Qt Graphs `LineSeries` |
| `Surface2D` | Force `Q3DSurface` height map |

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
| `Examples/Tutorial/` | Yes | Diffusion (1D/2D/3D), convection-diffusion, TVD, Poisson, wave, radial/spherical, etc. |
| `Examples/Validation/` | Yes | `heat_transfer_1d` runs the Dirichlet and Neumann cases and validates against the analytical `erf` solutions. |
| `Examples/External/Diffusion1DSpherical` | Yes | `diffusion_1d_spherical_transient` — transient spherical diffusion with a mass-conservation check. |
| `Examples/External/SteadyLidDrivenCavity` | No | Needs a SIMPLE / Rhie-Chow pressure-velocity coupling (`MomentumEq`, vector cell/face fields, collocated-grid divergence) not present in the C++ core. |
| `Examples/External/PhaseChangeEnthalpyMethod` | No | Needs a variable-coefficient `transientTerm` (cell-field `alpha`) and an enthalpy/liquid-fraction update loop. |
| `Examples/External/InjectionHClCoreFloodProblem` | No | Reactive multiphysics (wormhole acidizing) requiring coupled nonlinear solvers. |
| `Examples/Advanced/` (Buckley-Leverett) | No | Two-phase IMPES/fully-implicit solvers requiring `FaceVariable`/`CellVariable` arithmetic operators, `funceval`, variable-coefficient `transientTerm`, and block-coupled Jacobian assembly. |

The unconverted examples depend on library features (variable-coefficient transient terms, field arithmetic operators, block-coupled Newton assembly, momentum/pressure coupling) that are outside the current C++ core. They are left in `matlab/` as a reference for future work.
