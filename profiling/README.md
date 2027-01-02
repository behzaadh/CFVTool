# Which linear solver is fastest?

These programs run the same simulation with every linear solver of CFVTool and on different numbers of threads. They measure the whole simulation, not only the solver.

![Time of the whole simulation and speed-up for each solver](solver_performance.png)

- **With Intel oneMKL:** use the direct solver PARDISO with several threads. On 8 threads it needs 2.3 minutes, 8 times less than the default solver SparseLU. Even on one thread it is the fastest solver here. Keep the solver between the time steps with `PDESolver`, as these programs do; without it, PARDISO needs twice as long.
- **Without MKL:** use the iterative solver BiCGSTAB. It needs no extra library and is 2.4 times faster than SparseLU on one thread.
- **More threads help only PARDISO**, and 16 threads are only slightly faster than 8. The iterative solvers gain almost nothing, and BiCGSTAB becomes slower on 16 threads.

## Results

Time for the whole simulation in minutes:

| Program | Solver | 1 thread | 2 | 4 | 8 | 16 |
|---------|--------|------|------|------|------|------|
| `mkl_direct` | MKL PARDISO (direct) | 5.3 | 3.6 | 2.8 | 2.3 | **2.1** |
| `eigen_iterative_ilut` | Eigen BiCGSTAB (iterative) | 7.8 | 7.9 | 7.8 | **7.7** | 9.7 |
| `mkl_iterative_ilut` | MKL FGMRES (iterative) | 12.7 | 13.4 | 12.5 | **12.3** | 12.6 |
| `eigen_direct` | Eigen SparseLU (direct) | **18.7** | – | – | – | – |

[results.csv](results.csv) has the exact numbers. Each case was run once, so differences of a few percent mean nothing.

What `PDESolver` changes for PARDISO:

| | 1 thread | 2 | 4 | 8 | 16 |
|---|------|------|------|------|------|
| `solvePDE(mesh, M, b)`: new analysis in every solve | 11.2 | 7.7 | 6.0 | 5.0 | 5.0 |
| `PDESolver`: one analysis for each of the two equations | 5.3 | 3.6 | 2.8 | 2.3 | 2.1 |

All solvers need 835 time steps until the acid breaks through, and the final mean porosity agrees to six digits.

Why the speed-up is limited:

- **PARDISO:** a 2D matrix of this size is small for a parallel direct solver.
- **Iterative solvers:** computing the incomplete LU runs on one thread, and using it in every iteration hardly gets faster with more threads. In FGMRES, the orthogonalization inside MKL also runs on one thread.
- **The rest of the program** takes about 45 seconds on one thread: building the matrices and updating the rock properties. With PARDISO on 16 threads, this is a third of the time.

The result depends on the problem. In large 3D meshes, direct solvers need much more time and memory, and the iterative solver is usually faster. See [Choosing a solver](../docs/solvers_and_pipeline.md#choosing-a-solver).

## The simulation

[acidizing_core_flood.hpp](acidizing_core_flood.hpp) is the example `Examples/acidizing_core_flood.cpp` with a finer mesh of 500 x 125 cells. Acid flows through a carbonate core and dissolves channels (wormholes) until the pressure drop falls to 1 % of its initial value. Every time step solves two linear systems of about 64,000 unknowns: pressure and acid concentration.

Measured on two 10-core Intel Xeon E5-2687W v3 processors with Windows 11, Visual Studio 2022 (Release) and oneMKL 2026.3, one run at a time.

## Settings of the iterative solvers

The pressure system is difficult, because the permeability varies strongly. These settings matter:

- **Preconditioner:** both programs use `dropTolerance = 1e-4` and `fillFactor = 10`. With the default values, BiCGSTAB needed 11.8 instead of 7.8 minutes on one thread.
- **Tolerance of FGMRES:** `1e-12`. With the default `1e-10`, the error of the pressure was large enough to change the simulation: breakthrough came after 840 steps instead of 835. BiCGSTAB is accurate enough with `1e-10`.
- **The diagonal preconditioner** is not in the comparison. It did not converge within 10,000 iterations, neither with Eigen nor with MKL.

## Run it on your computer

Build with both libraries, or leave out `CFVTOOL_ENABLE_MKL` to compare only the solvers of Eigen:

```bash
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DCFVTOOL_BUILD_PROFILING=ON -DCFVTOOL_ENABLE_OPENMP=ON -DCFVTOOL_ENABLE_MKL=ON
cmake --build build --config Release
cmake --build build --config Release --target run_profiling
python profiling/plot_profiling.py
```

`run_profiling` uses 1, 2, 4 and 8 threads, takes more than an hour and overwrites `results.csv`. Close other programs first. The last command draws the figure and needs matplotlib.

For a quick look at one solver, start its program with the number of threads and of time steps:

```bash
build/profiling/mkl_direct 8 20
```

On Windows, programs that use MKL need its DLL folders on the `PATH`; CMake prints them. To choose other numbers of threads, run `python profiling/run_profiling.py --help`.
