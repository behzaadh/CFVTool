# Build From Source & Quick Start

:::{tip}
**You only want to use CFVTool?** Then skip this page: [](ready_packages.md) shows how to install it for Python with one command, or download the compiled library for C++.
:::

:::{admonition} Learning Objectives
:class: tip
By the end of this page you will be able to:
- Build **CFVTool** and its 30+ verified examples with CMake and C++17.
- Choose optional build flags (OpenMP, Fluid Properties, Qt Graphs, Python/MATLAB/Julia).
- Run a minimal 2D diffusion simulation in C++, Python, MATLAB, or Julia.
:::

## Prerequisites

- **C++17 compiler**. Visual Studio 2022 and MinGW (GCC 13 and 15) are tested on Windows.
- **CMake 3.14+** (`cmake` on your `PATH`).
- **Eigen 5.0.0** — included; CMake extracts it.
- *(Optional)* **ParaView** for visualizing `.vtu` output files.

## Building CFVTool from Source

Clone the repository, configure in **Release** mode, and run the test suite:

```bash
git clone https://github.com/behzaadh/CFVTool.git
cd CFVTool

cmake -B build -S .
cmake --build build --config Release
ctest --test-dir build -C Release
```

:::{important}
**Always build in Release mode.** Without compiler optimization (`-O3` / `--config Release`), the linear solvers are many times slower. Use Debug mode only when tracking down out-of-bounds array indices.
:::

If you are offline (no internet to fetch GoogleTest), disable unit tests with:

```bash
cmake -B build -S . -DCFVTOOL_BUILD_TESTS=OFF
```

## Optional Build Flags

Pass any of these flags to the first `cmake` command (e.g., `-DCFVTOOL_ENABLE_OPENMP=ON`):

| CMake Option | What It Adds | Requirements |
|---|---|---|
| `CFVTOOL_ENABLE_MKL` *(ON)* | Multi-threaded **PARDISO** (direct) and **FGMRES** (iterative) solvers, if Intel oneMKL is installed where the program runs | None to build |
| `CFVTOOL_ENABLE_OPENMP` | Multi-threaded matrix–vector products for **BiCGSTAB** | OpenMP compiler |
| `CFVTOOL_ENABLE_FLUID_PROPERTIES` | IAPWS-IF97 steam tables + $\text{CO}_2$, brine & $\text{N}_2$ properties | None |
| `CFVTOOL_ENABLE_QT_GRAPHS` | Interactive 1D/2D live plots (`showScalarFieldQt`) | Qt 6.8+ (`Graphs`), CMake 3.25+ |
| `CFVTOOL_BUILD_PYTHON` | Python module `cfvtool4py` (NumPy / SciPy arrays) | Python, NumPy, SciPy, pybind11 |
| `CFVTOOL_BUILD_MATLAB` | MATLAB package `cfvtool` (MEX) | MATLAB R2018a+ |
| `CFVTOOL_BUILD_JULIA` | Julia package `CFVTool` | Julia 1.10+ |
| `CFVTOOL_BUILD_TESTS` *(ON)* | GoogleTest unit tests | GoogleTest |
| `CFVTOOL_BUILD_EXAMPLES` *(ON)* | The programs in `Examples/`, which are also tests | None |

## Using CFVTool in Your Own CMake Project

CMake can download and build CFVTool together with your program. Add to your `CMakeLists.txt`:

```cmake
include(FetchContent)
FetchContent_Declare(CFVTool GIT_REPOSITORY https://github.com/behzaadh/CFVTool.git GIT_TAG main)
FetchContent_MakeAvailable(CFVTool)

add_executable(my_simulation main.cpp)
target_link_libraries(my_simulation PRIVATE CFVTool::CFVTool)
```

If CFVTool is already in a subdirectory of your project, `add_subdirectory(CFVTool)` replaces the first three lines.

## Quick Start in Four Languages

All four interfaces expose the **same finite-volume function names**. Here is steady 2D diffusion $\nabla \cdot (-\nabla \phi) = 0$ on a $50 \times 50$ square with $\phi = 1$ on the left and $\phi = 0$ on the right:

::::{tab-set}

:::{tab-item} C++17
```cpp
#include "cfvtool.h"
#include <iostream>

int main()
{
    using namespace CFVTool;

    const MeshStructure mesh = createMesh2D(50, 50, 1.0, 1.0).MS;
    BoundaryCondition BC = createBC(mesh);
    BC.Left.A.setZero();  BC.Left.B.setOnes();  BC.Left.C.setOnes();
    BC.Right.A.setZero(); BC.Right.B.setOnes(); BC.Right.C.setZero();

    const auto [Mbc, rhs] = boundaryCondition(BC);
    const SpMat M = Mbc - diffusionTerm(createFaceVariable(mesh, 1.0));
    const CellVariable phi = solvePDE(mesh, M, rhs);

    exportVtu(mesh, phi, "diffusion2d.vtu");
    std::cout << "Mean interior phi = " << interiorValues(phi).mean() << '\n';
}
```
:::

:::{tab-item} Python (cfvtool4py)
```python
import cfvtool4py as cfv

mesh = cfv.createMesh2D(50, 50, 1.0, 1.0)
bc = cfv.createBC(mesh)
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1
bc.right.a, bc.right.b, bc.right.c = 0, 1, 0

M_bc, rhs = cfv.boundaryCondition(bc)
M = M_bc - cfv.diffusionTerm(cfv.createFaceVariable(mesh, 1.0))
phi = cfv.solvePDE(mesh, M, rhs)

print("Mean interior phi =", phi.interior.mean())  # 50x50 NumPy array
```
:::

:::{tab-item} MATLAB (cfvtool)
```matlab
addpath build/matlab
import cfvtool.*

mesh = createMesh2D(50, 50, 1, 1);
BC = createBC(mesh);
BC.left.a(:) = 0;  BC.left.b(:) = 1;  BC.left.c(:) = 1;
BC.right.a(:) = 0; BC.right.b(:) = 1; BC.right.c(:) = 0;

[Mbc, RHS] = boundaryCondition(BC);
M = Mbc - diffusionTerm(createFaceVariable(mesh, 1));
phi = solvePDE(mesh, M, RHS);
surf(interiorValues(phi))
```
:::

:::{tab-item} Julia (CFVTool)
```julia
push!(LOAD_PATH, "build/julia")
using CFVTool

mesh = createMesh2D(50, 50, 1.0, 1.0)
BC = createBC(mesh)
BC.left.a = 0;  BC.left.b = 1;  BC.left.c = 1
BC.right.a = 0; BC.right.b = 1; BC.right.c = 0

Mbc, RHS = boundaryCondition(BC)
M = Mbc - diffusionTerm(createFaceVariable(mesh, 1.0))
phi = solvePDE(mesh, M, RHS)
@show sum(interiorValues(phi)) / length(interiorValues(phi))
```
:::

::::

Ready to see a full transient simulation step by step? Continue to [](first_simulation.md).
