# Python, MATLAB & Julia Interfaces

CFVTool provides native bindings for **Python** (`cfvtool4py`), **MATLAB** (`cfvtool`), and **Julia** (`CFVTool`), all powered by the exact same compiled C++17 core and exposing identical function names.

Full build instructions and test scripts live in [`interfaces/README.md`](https://github.com/behzaadh/CFVTool/blob/main/interfaces/README.md).

:::{tip}
For Python, you don't have to build anything: `pip install cfvtool4py`. See [](../getting_started/ready_packages.md).
:::

## Building the Language Bindings

::::{tab-set}

:::{tab-item} Python (`cfvtool4py`)
```bash
pip install numpy scipy pybind11
cmake -B build -S . -DCFVTOOL_BUILD_PYTHON=ON \
      -Dpybind11_DIR="$(python -m pybind11 --cmakedir)"
cmake --build build --config Release
```
Add `build/python` to `PYTHONPATH`. Fields return **NumPy arrays** and operators return **SciPy sparse matrices**.
:::

:::{tab-item} MATLAB (`cfvtool`)
```bash
cmake -B build -S . -DCFVTOOL_BUILD_MATLAB=ON
cmake --build build --config Release
```
Add `build/matlab` to your MATLAB path (`addpath build/matlab; import cfvtool.*`). Can live side-by-side with original `FVTool`.
:::

:::{tab-item} Julia (`CFVTool`)
```bash
cmake -B build -S . -DCFVTOOL_BUILD_JULIA=ON
cmake --build build --config Release
```
Add `push!(LOAD_PATH, "build/julia"); using CFVTool`. Matrices are native Julia `SparseArrays` and fields support dot broadcasting (`exp.(phi)`).
:::

::::

## Reusing Factorizations Across Time Steps

All three bindings expose `PDESolver` so long transient loops reuse LU / PARDISO factorizations:

::::{tab-set}

:::{tab-item} Python
```python
solver = cfv.PDESolver()
for step in range(200):
    Mt, RHSt = cfv.transientTerm(phi, dt)
    phi = solver.solvePDE(mesh, Mt + M_static, RHSt + rhs_bc)
```
:::

:::{tab-item} MATLAB
```matlab
solver = PDESolver;
for step = 1:200
    [Mt, RHSt] = transientTerm(phi, dt);
    phi = solver.solvePDE(mesh, Mt + M_static, RHSt + rhs_bc);
end
```
:::

:::{tab-item} Julia
```julia
solver = PDESolver()
for step in 1:200
    Mt, RHSt = transientTerm(phi, dt)
    phi = solvePDE(solver, mesh, Mt + M_static, RHSt + rhs_bc)
end
```
:::

::::

## Performance Comparison vs. Original Toolboxes

On the full 2D acidizing core-flood benchmark (62,500 cells, 835 time steps, documented in `profiling/README.md`):

| Implementation | MATLAB | Julia |
|---|---|---|
| Original toolbox (`FVTool` / `JFVTool.jl`) | 9.5 min | 9.5 min |
| **CFVTool + Intel oneMKL (8 threads)** | **3.1 min** | **2.5 min** |
| CFVTool without MKL (native direct solver) | 9.7 min | 6.3 min |
