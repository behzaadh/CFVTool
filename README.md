# CFVTool

CFVTool is a C++17 library that solves convection-diffusion equations with the finite-volume method on structured meshes. You build an equation from its terms, as you would write it on paper, and can call the library from C++, Python, MATLAB and Julia.

> **Want to learn more?** Visit the interactive **[CFVTool Documentation & Finite Volume Method Guide](https://behzaadh.github.io/CFVTool/)** for step-by-step FVM theory, illustrated explanations, worked tutorials, code architecture walkthroughs, and the C++ API reference.

![Results of four examples: wormholes in an acidized core, diffusion in a half ring, waterflood of a heterogeneous reservoir and lid-driven cavity](docs/images/example_results.png)

The general equation for an unknown $\phi$, such as a temperature, concentration, pressure or saturation, is

$$
\alpha \frac{\partial\phi}{\partial t} +
\nabla\cdot(\mathbf{u} \phi) +
\nabla\cdot(-\mathcal{D}\nabla\phi) +
\beta \phi + \gamma = 0
$$

with the boundary condition $A \partial\phi/\partial x + B \phi = C$ on every side ($y$ or $z$ instead of $x$ on the other sides).

## Features

- **Meshes:** 1D, 2D and 3D in Cartesian and cylindrical coordinates, 2D polar, and 1D and 3D spherical; uniform or with your own cell sizes
- **Convection:** central, upwind and TVD schemes with flux limiters such as SUPERBEE, van Leer and MUSCL
- **Time:** implicit and explicit Euler steps
- **Coefficients:** constant or different in every cell, with harmonic, arithmetic, geometric, upwind and TVD averages on the faces
- **Boundary conditions:** fixed value, fixed gradient, mixed (Robin) and periodic
- **Coupled equations:** several unknowns in one system, for example pressure and saturation with Newton iterations
- **Linear solvers:** direct and iterative, on several threads if Intel oneMKL is installed
- **Porous media:** relative permeability, capillary pressure and random permeability fields
- **Fluid properties (optional):** water and steam (IAPWS-IF97), CO2, brine and nitrogen
- **Output:** VTK files for [ParaView](https://www.paraview.org/), and interactive plots with Qt (optional)

## Use it without compiling

You don't need to know C++ or CMake to use CFVTool. In Python 3.10 or later, on Windows, Linux or macOS:

```bash
python -m pip install cfvtool4py
```

On Windows and Linux, `python -m pip install "cfvtool4py[mkl]"` also installs Intel oneMKL, for large problems on several processor cores.

For C++, download the zip file for your system from the [latest release](https://github.com/behzaadh/CFVTool/releases/latest). It contains the compiled library and a small project to start with.

**[Step-by-step instructions](https://behzaadh.github.io/CFVTool/getting_started/ready_packages.html)** show everything from installing Python or a compiler to your first picture. MATLAB and Julia have no ready package yet: build them from the source code, as described in [interfaces](interfaces/README.md).

## Build from the source code

You need CMake 3.14 or later and a C++17 compiler. Visual Studio 2022 and MinGW (GCC 13 and 15) are tested on Windows, and GCC 15 on Linux. On Ubuntu, `sudo apt install build-essential cmake` installs both. Eigen is included:

```bash
git clone https://github.com/behzaadh/CFVTool.git
cd CFVTool
cmake -B build -S .
cmake --build build --config Release
ctest --test-dir build -C Release
```

The first configuration downloads GoogleTest. Without internet access, add `-DCFVTOOL_BUILD_TESTS=OFF`.

In VS Code, `Ctrl+Shift+B` builds the library and **Tasks: Run Test Task** runs the unit tests, on Windows and on Linux. The [tasks](.vscode/tasks.json) for GCC work on both systems (on Windows with MinGW), those for MSVC only on Windows.

### Your first simulation

A flow carries a warm front into a cold channel, while heat also spreads by diffusion:

```cpp
#include "cfvtool.h"
#include <iostream>

int main()
{
    using namespace CFVTool;

    const MeshStructure mesh = createMesh2D(100, 50, 2.0, 1.0).MS; // cells and lengths in x and y

    BoundaryCondition BC = createBC(mesh); // zero gradient on all sides
    BC.Left.A.setZero();                   // phi = 1 on the left: A dphi/dx + B phi = C
    BC.Left.B.setOnes();
    BC.Left.C.setOnes();
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    FaceVariable u = createFaceVariable(mesh, 1.0); // velocity ...
    u.Yvalue.setZero();                             // ... only in x
    const FaceVariable D = createFaceVariable(mesh, 0.01); // diffusivity
    const SpMat M = convectionUpwindTerm(u) - diffusionTerm(D) + Mbc;

    CellVariable phi = createCellVariable(mesh, 0.0);
    const double dt = 0.01;
    for (int step = 0; step < 100; ++step)
    {
        const auto [Mt, RHSt] = transientTerm(phi, dt);
        phi = solvePDE(mesh, Mt + M, RHSt + RHSbc);
    }

    exportVtu(mesh, phi, "front.vtu"); // open this file in ParaView
    std::cout << "mean of phi: " << interiorValues(phi).mean() << '\n';
}
```

### Use it in your CMake project

CMake can download and build CFVTool together with your program. Add to your `CMakeLists.txt`:

```cmake
include(FetchContent)
FetchContent_Declare(CFVTool GIT_REPOSITORY https://github.com/behzaadh/CFVTool.git GIT_TAG main)
FetchContent_MakeAvailable(CFVTool)

add_executable(my_simulation main.cpp)
target_link_libraries(my_simulation PRIVATE CFVTool::CFVTool)
```

If CFVTool is already in a folder of your project, `add_subdirectory(CFVTool)` replaces the three lines. With an installed or downloaded library, use `find_package(CFVTool)` as in [cmake/example](cmake/example/CMakeLists.txt).

Build your project in Release mode: without optimization, the solvers are many times slower.

## Examples

The programs in [Examples](Examples) are built with the library. Most of them check their result against an exact or published solution.

| Topic | Programs |
|-------|----------|
| First steps | `diffusion_tutorial_1d`, `_2d` and `_3d`, `diffusion_dirichlet`, `diffusion_explicit`, `poisson_example`, `variables_in_space` |
| Cylindrical and spherical meshes | `diffusion_radial_2d`, `diffusion_spherical_1d`, `diffusion_1d_spherical_transient` |
| Convection and tracers | `convection_diffusion_1d`, `_2d` and `_3d`, `convection_diffusion_transient_1d`, `convection_tvd`, `tracer_tvd`, `wave_equation_1d` |
| Heat transfer | `heat_transfer_1d`, `heat_conduction_fin`, `phase_change_enthalpy` (melting ice), `coupled_domains` |
| Navier-Stokes | `channel_flow`, `lid_driven_cavity` |
| Two-phase flow in reservoirs | `two_phase_implicit`, `two_phase_impes`, `fractured_reservoir`, `low_salinity_1d`, `capillary_pressure_fit` |
| Reactive flow | `reaction_diffusion_1d`, `acidizing_core_flood` (wormholes in carbonate rock) |
| Choice of the solver | `solver_comparison` |

Run them in `build/Examples`, for example `./diffusion_tutorial_2d`, or `Release\diffusion_tutorial_2d` with Visual Studio. They write `.vtu` files to the folder `output`. The comment at the top of each source file explains the problem and, where there are several cases, how to choose one.

## Performance

Most of the time of a large simulation goes into the linear systems, so the choice of the solver matters. This is the time for a complete acidizing simulation with 62,500 cells and 835 time steps:

![Time of the whole simulation and speed-up for each solver on 1 to 16 threads](profiling/solver_performance.png)

- **With Intel oneMKL**, the direct solver PARDISO on 8 threads takes 2.3 minutes instead of 18.7 with the default solver.
- **Without extra libraries**, the iterative solver BiCGSTAB takes 7.8 minutes on one thread.

You choose the solver in the program:

```cpp
setSolverThreads(8);
SolverOptions options;
options.solver = LinearSolver::Iterative; // the default is Direct
phi = solvePDE(mesh, M, RHS, options);
```

In a simulation with many time steps, keep the solver. It then repeats only the work that a new matrix needs:

```cpp
PDESolver solver; // before the time loop, one for each equation
phi = solver.solvePDE(mesh, M, RHS); // in every time step
```

- **The matrix stays the same**, as in the first simulation above: the direct solvers factorize it only once. On a mesh of 300 x 150 cells, this was 16 times faster.
- **Only the values change**, as in the acidizing simulation: PARDISO analyses the structure only once, which halved the time. The measurement above includes this.

The [profiling](profiling/README.md) folder has all results, the settings and the programs to repeat the measurement. [Choosing a solver](docs/solvers_and_pipeline.md#choosing-a-solver) gives advice for other problems, such as 3D meshes.

## Python, MATLAB and Julia

All interfaces use the same function names as C++. In Python, the values of a field are a NumPy array and matrices are SciPy sparse matrices:

```python
import cfvtool4py as cfv

mesh = cfv.createMesh2D(50, 50, 1.0, 1.0)
bc = cfv.createBC(mesh)
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1      # a dphi/dx + b phi = c
bc.right.a, bc.right.b, bc.right.c = 0, 1, 0
M_bc, rhs = cfv.boundaryCondition(bc)
M = M_bc - cfv.diffusionTerm(cfv.createFaceVariable(mesh, 1.0))
phi = cfv.solvePDE(mesh, M, rhs)
print(phi.interior)                            # NumPy array of 50 x 50 values
```

The [interfaces](interfaces/README.md) folder explains how to install or build them and has the same example for MATLAB and Julia.

### Is the C++ backend faster than the original toolboxes?

This is the time for the acidizing simulation of the section [Performance](#performance). In each language, the original toolbox and CFVTool run the same script:

| | MATLAB | Julia |
|---|------|------|
| Original toolbox (FVTool, JFVTool) | 9.5 min | 9.5 min |
| CFVTool with MKL, 8 threads | **3.1 min** | **2.5 min** |
| CFVTool without MKL, default solver | 9.7 min | 6.3 min |

The original toolboxes and the last row use the number of threads that was fastest. Without MKL, the interfaces use the direct solver of MATLAB or Julia. In MATLAB, CFVTool is then only as fast as the original. The full comparisons for [MATLAB](profiling/README.md#matlab-c-backend-or-original-toolbox) and [Julia](profiling/README.md#julia-c-backend-or-original-package) have all cases and advice.

## Build options

These are off by default, unless the table says something else. Add them to the first `cmake` command, for example `-DCFVTOOL_BUILD_PYTHON=ON`.

| Option | Adds | Needs |
|--------|------|-------|
| `CFVTOOL_ENABLE_MKL` (on) | The solvers PARDISO (direct) and FGMRES (iterative) on several threads, if oneMKL is installed where the program runs | Nothing to build; later [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html) |
| `CFVTOOL_ENABLE_OPENMP` | Several threads for the iterative solver BiCGSTAB | Compiler with OpenMP |
| `CFVTOOL_ENABLE_FLUID_PROPERTIES` | [Steam tables](src/physics/SteamTables.hpp) and [CO2, brine and nitrogen](src/physics/FluidProperties.hpp) | – |
| `CFVTOOL_ENABLE_QT_GRAPHS` | [Interactive plots](docs/visualization.md#qt-graphs-optional-interactive) | Qt 6.8+ with Qt Graphs, CMake 3.25+ |
| `CFVTOOL_BUILD_PYTHON` | [Python module](interfaces/README.md#python) | Python with NumPy and SciPy, pybind11 |
| `CFVTOOL_BUILD_MATLAB` | [MATLAB package](interfaces/README.md#matlab) | MATLAB R2018a+ |
| `CFVTOOL_BUILD_JULIA` | [Julia package](interfaces/README.md#julia) | Julia 1.10+ |
| `CFVTOOL_BUILD_PROFILING` | Programs that [measure the solvers](profiling/README.md) | Python for the scripts |
| `CFVTOOL_BUILD_TESTS` (on) | Unit tests | GoogleTest (downloaded) |
| `CFVTOOL_BUILD_EXAMPLES` (on) | The programs in [Examples](Examples) | – |

With GCC or Clang, the default is an optimized build. Use `-DCMAKE_BUILD_TYPE=Debug` to also check array indices; with Visual Studio, build with `--config Debug`.

## Documentation

To learn how the Finite Volume Method works and how CFVTool implements it step by step, visit the online **[CFVTool Educational Guide & Documentation](https://behzaadh.github.io/CFVTool/)** (including the **[C++ Doxygen API Reference](https://behzaadh.github.io/CFVTool/api/)**), built automatically with Sphinx and deployed to GitHub Pages by [`.github/workflows/docs.yml`](.github/workflows/docs.yml).

To build the educational website locally:

```bash
pip install -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html
```

Then open `docs/_build/html/index.html` in your browser.

The figures are part of the repository. [`docs/scripts/generate_figures.py`](docs/scripts/generate_figures.py) draws them again with results of CFVTool. It needs the [Python module](interfaces/README.md#python), the built examples and `pip install numpy scipy matplotlib`. With `--check`, it only lists the figures that no longer agree with the library.

The source reference pages in [docs](docs/mainpage.md) also build with [Doxygen](https://www.doxygen.nl/):

- **Start here:** [diffusion tutorial](docs/tutorial_diffusion.md)
- **Theory:** [finite volumes](docs/fv_fundamentals.md), [meshes](docs/mesh_and_indexing.md), [fields](docs/fields.md), [boundary conditions](docs/boundary_conditions.md), [operators](docs/discretization_operators.md)
- **Practice:** [solvers and complete workflow](docs/solvers_and_pipeline.md), [visualization](docs/visualization.md), [source code map](docs/code_map.md)

With Doxygen installed, `cmake --build build --target doc` creates the C++ API reference (`build/Doxygen/html/html/index.html`).

## Tests

`ctest` runs the unit tests and the examples; the longest examples run only their first part. To run only the unit tests:

```bash
ctest --test-dir build -C Release -L unit
```

Some tests compare the matrices with those of the original MATLAB toolbox.

## Licence and acknowledgements

CFVTool is available under the [BSD 2-Clause License](LICENSE).

CFVTool started as a C++ version of the MATLAB toolbox [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool) by Ali Akbar Eftekhari, and most examples come from there. The [profiling](profiling/README.md) compares it with FVTool and with its Julia version [JFVTool](https://github.com/FiniteVolumeTransportPhenomena/JFVTool.jl). The steam tables are translated from [IAPWS_IF97](https://github.com/mikofski/IAPWS_IF97) by Mark Mikofski; its BSD licence is in [SteamTables.cpp](src/physics/SteamTables.cpp).
