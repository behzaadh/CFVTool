# Python, MATLAB and Julia interfaces

The library can be called from Python (`cfvtool4py`), MATLAB (`cfvtool`) and Julia (`CFVTool`). Functions have the same names as in C++, and fields support arithmetic such as `2 * phi + 1`.

For Python, there is a [ready package](https://behzaadh.github.io/CFVTool/getting_started/ready_packages.html) that you install without compiling. MATLAB and Julia are built from the source code, which needs CMake and a C++17 compiler.

## Python

```bash
pip install cfvtool4py          # ready package
pip install "cfvtool4py[mkl]"   # with Intel oneMKL, on Windows and Linux
```

To build it from the source code, run `pip install .` in the folder of this repository. For work on the interface itself, build it with CMake, which also runs its tests:

```bash
pip install numpy scipy pybind11
cmake -B build -S . -DCFVTOOL_BUILD_PYTHON=ON -Dpybind11_DIR="$(python -m pybind11 --cmakedir)"
cmake --build build --config Release
```

Instead of installing pybind11, you can extract its source to `3rdParty/pybind11`. Then `pybind11_DIR` is not needed. If you have several versions of Python, choose one with `-DPython_EXECUTABLE=...`.

Then add `build/python` to `PYTHONPATH`.

A first program:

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

Matrices are SciPy sparse matrices. `help(cfv.SolverOptions)` lists the options of the solver. A complete script is [python/example.py](python/example.py).

The ready package, and a build with `CFVTOOL_ENABLE_FLUID_PROPERTIES`, also has the steam tables and the other fluid properties.

## MATLAB

```bash
cmake -B build -S . -DCFVTOOL_BUILD_MATLAB=ON
cmake --build build --config Release
```

If you have several versions of MATLAB, choose one with `-DMatlab_ROOT_DIR="C:/Program Files/MATLAB/R2026a"`.

The functions are in the package `cfvtool`, so they can be used next to the original toolbox FVTool:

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

`solvePDE(mesh, M, RHS)` without options uses the fastest direct solver of your computer: PARDISO with [Intel oneMKL](#with-intel-onemkl), and otherwise the solver behind the backslash operator of MATLAB. Choose another one with `'solver', 'iterative'` or with `'library'` (`'MKL'`, `'MATLAB'` or `'Eigen'`); `help cfvtool.solvePDE` lists all options. `setSolverThreads` sets the threads of MKL and Eigen, and `maxNumCompThreads` those of MATLAB.

A complete script is [matlab/example.m](matlab/example.m). The fluid properties are not available in MATLAB.

## Julia

```bash
cmake -B build -S . -DCFVTOOL_BUILD_JULIA=ON
cmake --build build --config Release
```

This needs no other package, and Julia itself only for the tests. In Julia 1.10 or later:

```julia
push!(LOAD_PATH, "build/julia")
using CFVTool

mesh = createMesh2D(50, 50, 1, 1)
BC = createBC(mesh)
BC.left.a = 0;  BC.left.b = 1;  BC.left.c = 1    # a*dphi/dx + b*phi = c
BC.right.a = 0; BC.right.b = 1; BC.right.c = 0
Mbc, RHS = boundaryCondition(BC)
M = Mbc - diffusionTerm(createFaceVariable(mesh, 1))
phi = solvePDE(mesh, M, RHS; solver=:iterative)
interiorValues(phi)                              # Matrix of 50 x 50 values
```

To have the package in every session, run `using Pkg; Pkg.develop(path="build/julia/CFVTool")` once. A complete script is [julia/example.jl](julia/example.jl), and `?solvePDE` explains a function.

- **Matrices** are those of `SparseArrays`, so you can join coupled equations with `[M11 M12; M21 M22]` and solve them with `solveBlockPDE`.
- **Fields** work with a dot like arrays: `exp.(phi)`, or `@. K0 * (phi / 0.2)^3`.
- **The direct solver** is PARDISO with [Intel oneMKL](#with-intel-onemkl), and otherwise the one of Julia (UMFPACK). Choose another one with `library=:mkl`, `:julia` or `:eigen`; `?SolverOptions` lists all options. `setSolverThreads` sets the threads of MKL and Eigen, and `LinearAlgebra.BLAS.set_num_threads` those of Julia. In our tests, the solver of Julia was fastest on one thread.
- **Fluid properties** need `CFVTOOL_ENABLE_FLUID_PROPERTIES`: `CFVTool.IF97.h_pT(1, 300)`.

Programs for the package [JFVTool](https://github.com/FiniteVolumeTransportPhenomena/JFVTool.jl) need few changes, because names such as `solveLinearPDE`, `boundaryConditionTerm` and `cellEval` work too. These are different:

| JFVTool | CFVTool |
|---------|---------|
| `convectionTvdTerm(u, phi, fluxLimiter("SUPERBEE"))` | `convectionTvdTerm(u, phi, "SUPERBEE")` |
| `FactorizedSolver(M)` | `PDESolver()`, which notices when the matrix changes |
| `a == b` compares each value | `a .== b` |

## Many time steps

Create a solver before the time loop, one for each equation. It repeats only the work that a new matrix needs, which can [save much time](../docs/solvers_and_pipeline.md#many-time-steps):

```python
solver = cfv.PDESolver()
phi = solver.solvePDE(mesh, M, rhs)   # in every time step
```

```matlab
solver = PDESolver;
phi = solver.solvePDE(mesh, M, RHS);  % in every time step
```

```julia
solver = PDESolver()
phi = solvePDE(solver, mesh, M, RHS)  # in every time step
```

## With Intel oneMKL

Install [oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl-download.html), or for Python `cfvtool4py[mkl]`. All interfaces then find it by themselves, and you don't have to build them again. `hasMKL` tells whether it was found. If it is in an unusual folder, call `setMKLFolder` before the first solver. There is no oneMKL for macOS.

Tested on Windows with Python 3.10, MATLAB R2026a and Julia 1.13, and on Linux with Python 3.14 and Julia 1.11. The MATLAB interface is not tested on Linux.
