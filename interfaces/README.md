# Python and MATLAB interfaces

The library can be called from Python (`cfvtool4py`) and from MATLAB (`cfvtool`). Functions have the same names as in C++, and fields support arithmetic such as `2 * phi + 1`.

First extract Eigen as described in the [main README](../README.md#get-started).

## Python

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

Matrices are SciPy sparse matrices. `help(cfv.SolverOptions)` lists the options of the solver. A complete script is [python/example.py](python/example.py).

With `CFVTOOL_ENABLE_FLUID_PROPERTIES`, the module also has the steam tables and the other fluid properties.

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

`help cfvtool.solvePDE` lists the options of the solver. A complete script is [matlab/example.m](matlab/example.m). The fluid properties are not available in MATLAB.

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

## With Intel oneMKL

With `CFVTOOL_ENABLE_MKL`, Python finds the DLLs of MKL by itself. MATLAB needs their folders on the `PATH` when it starts; CMake prints the folders.

Tested on Windows with Python 3.10 and MATLAB R2026a.
