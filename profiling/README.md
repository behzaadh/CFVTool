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

## MATLAB: C++ backend or original toolbox?

CFVTool can also be used from MATLAB, with the calculations in C++ ([interface](../interfaces/README.md#matlab)). This comparison runs the same acidizing simulation in MATLAB R2026a, once with this C++ backend and once with the original toolbox [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool), which is written in MATLAB. Both run the same script, [acidizing_core_flood.m](matlab/acidizing_core_flood.m).

![Time of the simulation in MATLAB with the original toolbox and with the C++ backend](matlab/matlab_performance.png)

| Toolbox | Solver | Threads | Linear solver [min] | Rest [min] | Total [min] | Compared with the original on as many threads |
|---------|--------|---------|------|------|------|------|
| Original | backslash operator of MATLAB | 1 | 8.0 | 2.1 | 10.1 | |
| Original | backslash operator of MATLAB | 8 | 7.8 | 1.6 | 9.5 | |
| C++ backend | MKL PARDISO | 1 | 4.2 | 1.2 | 5.4 | 1.9 times faster |
| C++ backend | MKL PARDISO | 8 | 1.9 | 1.3 | **3.1** | 3.0 times faster |
| C++ backend | backslash operator, the default without MKL | 1 | 8.4 | 1.3 | 9.7 | about the same |
| C++ backend | backslash operator, the default without MKL | 8 | 8.4 | 1.3 | 9.7 | about the same |
| C++ backend | BiCGSTAB (iterative) | 1 | 7.4 | 1.3 | 8.7 | 1.2 times faster |
| C++ backend | SparseLU | 1 | 17.6 | 1.3 | 18.9 | 1.9 times slower |

- **The solver decides.** Build the interface with `CFVTOOL_ENABLE_MKL`, and keep the solver between the time steps with `cfvtool.PDESolver`, as this script does.
- **Without MKL**, the interface solves with the backslash operator of MATLAB, so it is about as fast as the original. The iterative solver (`'solver', 'iterative'`) was slightly faster here. Avoid `'library', 'Eigen'` for the direct solver on large meshes.
- **The rest of the simulation** is 1.3 to 1.7 times faster. The gain is limited because MATLAB still calculates the rock properties in both cases, and the interface copies fields and matrices between MATLAB and C++.
- **A pure C++ program** needs 2.3 instead of 3.1 minutes with PARDISO on 8 threads.

All runs need 835 time steps, and the final mean porosity agrees to seven digits. The computer is the one described above, and each case was run once. [results.csv](matlab/results.csv) has the exact numbers.

To repeat the measurement, build the interface, start MATLAB with the DLL folders of MKL on the `PATH`, and run in the folder of this repository:

```matlab
addpath profiling/matlab
run_profiling('build/matlab', 'C:/path/to/FVTool')
```

This takes about 75 minutes. `python profiling/matlab/plot_results.py` then draws the figure.

## Julia: C++ backend or original package?

The same comparison in Julia 1.13, between the [Julia interface](../interfaces/README.md#julia) and the original package [JFVTool](https://github.com/FiniteVolumeTransportPhenomena/JFVTool.jl), which is written in Julia. Both run the script [acidizing_core_flood.jl](julia/acidizing_core_flood.jl).

| Package | Solver | Threads | Linear solver [min] | Rest [min] | Total [min] | Compared with the fastest run of the original |
|---------|--------|---------|------|------|------|------|
| Original | UMFPACK, the solver of Julia | 1 | 7.2 | 2.2 | 9.5 | |
| Original | UMFPACK, the solver of Julia | 8 | 11.0 | 2.4 | 13.3 | |
| C++ backend | MKL PARDISO | 1 | 4.4 | 1.1 | 5.5 | 1.7 times faster |
| C++ backend | MKL PARDISO | 8 | 1.5 | 1.0 | **2.5** | 3.8 times faster |
| C++ backend | UMFPACK, the default without MKL | 1 | 5.4 | 0.9 | 6.3 | 1.5 times faster |

- **With MKL**, a simulation in Julia is almost as fast as the pure C++ program, which needs 2.3 minutes on 8 threads.
- **Without MKL**, both use the same solver. The C++ backend is faster because `PDESolver` analyses the positions of the nonzero entries only once.
- **Use one thread for the solver of Julia.** It was slower on 8 threads. Julia often starts with more: set `LinearAlgebra.BLAS.set_num_threads(1)`.

All runs need 835 time steps, and the final mean porosity agrees to seven digits. Each case was run once, after two time steps in which Julia compiles the functions. [results.csv](julia/results.csv) has the exact numbers.

To repeat the measurement, build the interface and install both packages in Julia, in the folder of this repository:

```julia
using Pkg
Pkg.develop(path="build/julia/CFVTool")
Pkg.add("JFVTool")
```

Then run each case, for example `julia profiling/julia/acidizing_core_flood.jl cfvtool mkl 8`. The comment at the top of the script lists the choices. A run adds a line to `results.csv`.
