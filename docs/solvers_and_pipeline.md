# Solvers and End-to-End Pipeline

## Linear system

After discretization the discrete problem is

$$
\mathbf{M} \boldsymbol{\phi} = \mathbf{b}
$$

where $\boldsymbol{\phi}$ includes ghost-cell unknowns. `solvePDE` (`solvers/SolvePDE.cpp`) computes $\boldsymbol{\phi}$ and wraps it in a `CellVariable`.

## solvePDE algorithm

1. Scale rows and columns to a largest entry of 1, so that equations with very small coefficients are not mistaken for empty ones.
2. Solve with `Eigen::SparseLU`, or with the solver chosen in `SolverOptions`.
3. Direct solver only: check that the solution satisfies the equations. If it does not, the matrix is singular. With fewer than 500 rows, a dense orthogonal decomposition then gives a least-squares solution, for example for a closed domain without a time term. A larger system throws an error.
4. Map solution vector back to `(Nx+2)×(Ny+2)` layout (or 3D flat vector).
5. Return `CellVariable(mesh, phival)`.

A failed solve throws `std::runtime_error`. Catch it in a Newton loop to retry with a smaller time step.

## Choosing a solver

`solvePDE`, `solveBlockPDE` and `solveLinearSystem` take an optional `SolverOptions`:

```cpp
SolverOptions options;
options.solver = LinearSolver::Iterative;            // default: Direct
options.library = SolverLibrary::MKL;                // default: Automatic
options.preconditioner = Preconditioner::Diagonal;   // default: ILUT
options.tolerance = 1e-8;                            // default: 1e-10
auto phi = solvePDE(mesh, M, b, options);
```

| `solver` | `library` | Method | Several threads |
|----------|-----------|--------|-----------------|
| `Direct` (default) | `Eigen` | `Eigen::SparseLU` | no |
| `Direct` (default) | `MKL` | PARDISO (`SparseLU` below 500 unknowns) | yes |
| `Iterative` | `Eigen` | BiCGSTAB | products with the matrix, with `CFVTOOL_ENABLE_OPENMP` |
| `Iterative` | `MKL` | FGMRES | products with the matrix and the preconditioner |

`MKL` needs [Intel oneMKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html) on the computer where the program runs. CFVTool is built without it, and searches it when the first large system is solved: in the folder of the environment variable `CFVTOOL_MKL`, the folder of `setMKLFolder`, `MKLROOT`, the `PATH` (on Linux `LD_LIBRARY_PATH`), and the standard folder of the installer. `hasMKL()` tells whether it was found. `CFVTOOL_MKL=off` switches it off, for example to get the same solver on every computer. `Automatic` takes MKL for the direct solver if it is available, and Eigen for the iterative solver. FGMRES is not the default because it was slower than BiCGSTAB in our tests: a large part of its work, the orthogonalization, runs on one thread inside MKL. It is useful when BiCGSTAB does not converge.

**FGMRES needs a smaller tolerance.** It makes the residual as small as possible, but on difficult systems the error of the solution stays much larger than the residual. In the acidizing simulation of the folder `profiling`, the pressure after 300 steps was wrong by 0.2 % with the default `tolerance = 1e-10`, while the error of BiCGSTAB was 10,000 times smaller. Set `options.tolerance = 1e-12` for FGMRES, and compare one time step with the direct solver.

Both iterative solvers use the preconditioner `ILUT` (incomplete LU: few iterations, but the factorization runs on one thread) or `Diagonal` (many cheap iterations).

Times in seconds for convection and diffusion with diffusivities between 0.03 and 30, on two 10-core Xeon E5-2687W v3 processors (10 threads for PARDISO and OpenMP):

| Mesh | SparseLU | PARDISO | BiCGSTAB, ILUT | BiCGSTAB, Diagonal | Same with OpenMP |
|------|----------|---------|------|----------|------------------|
| 2D 300², steady | 1.0 | 0.55 | 0.83 | 7.3 | 6.8 |
| 3D 25³, steady | 3.7 | 0.31 | 0.11 | 0.10 | 0.15 |
| 3D 40³, steady | 98 | 0.94 | 0.61 | 0.72 | 0.66 |
| 3D 60³, steady | — | 4.9 | 3.2 | 6.1 | 3.6 |
| 3D 60³, time step 0.001 | — | 5.0 | 1.7 | 1.1 | 0.63 |

Advice:

- **1D and 2D:** keep the direct solver, with MKL in a `PDESolver` (see "Many time steps" below). On large 2D meshes without MKL, try the iterative solver: with 500 x 125 cells it was 2.4 times faster than `SparseLU`.
- **Difficult systems with `ILUT`:** try `dropTolerance = 1e-4` and `fillFactor = 10`. This took a third off the time of the acidizing simulation.
- **3D:** use the iterative solver with `ILUT`. The time and memory of a direct solver grow much faster with the mesh.
- **Small time steps in 3D:** try `Diagonal`. The time term makes the system easy, and the cheap iterations win.
- **The iterative solver throws `std::runtime_error`** if it does not reach the tolerance. Closed domains without a time term and some coupled systems are difficult for it. Use the direct solver there.

`Examples/solver_comparison.cpp` times the solvers on your computer, for example `solver_comparison 3 40`.

Set the number of threads with `setSolverThreads(8)`, or with the environment variables `OMP_NUM_THREADS` (Eigen) and `MKL_NUM_THREADS` (MKL). More threads than physical cores do not help.

The folder [profiling](https://github.com/behzaadh/CFVTool/tree/main/profiling) measures a complete 2D simulation with every solver on 1 to 16 threads.

MKL is a separate library. CMake finds it in the standard folder of the Intel installer, or with `-DMKLROOT=...`. On Windows, the folders with `mkl_rt*.dll` and `libiomp5md.dll` must be on the `PATH` when a program runs. CMake prints them during the configuration, and CTest adds them for the tests.

### Many time steps

A `PDESolver` repeats only the work that a new matrix needs:

```cpp
PDESolver solver(options); // before the time loop, one for each equation
// in every time step:
phi = solver.solvePDE(mesh, M, b);
```

`solver.solveBlockPDE` and `solver.solveLinearSystem` work in the same way. What it saves depends on the matrix:

| Matrix in the next time step | Saved | Solvers | Gain in our tests |
|------------------------------|-------|---------|-------------------|
| The same: constant coefficients and time step | the factorization | both direct solvers | 16 times faster with `SparseLU` (300 x 150 cells, 100 time steps) |
| New values, nonzero entries at the same positions | the analysis of the positions | PARDISO | 2 times faster (acidizing simulation in the folder `profiling`) |
| Nonzero entries at other positions | nothing | | |

The iterative solvers accept a `PDESolver` too, but do not become faster.

PARDISO repeats its analysis automatically in three cases:

- **The positions change.** The operators leave out exact zeros, so this happens for example when a phase starts to flow in a cell.
- **The number of threads changes.**
- **The solution is less accurate than after a new analysis.** The analysis also chooses pivots from the values of the matrix, and these may not suit a later one.

`solver.factorizationCount()` and `solver.analysisCount()` tell how often this work was done. If both grow in every time step, `PDESolver` brings no gain. It holds the last factorization in memory until it is destroyed.

## Coupled equations

Equations that share a mesh are joined with `blockMatrix` and `blockVector`, and `solveBlockPDE` returns one field per unknown. MATLAB `M = [Mpp Mps; Msp Mss]; x = M\[bp; bs]` becomes:

```cpp
SpMat    M = blockMatrix({{Mpp, Mps}, {Msp, Mss}});
VectorXd b = blockVector({bp, bs});
auto     x = solveBlockPDE(mesh, M, b);   // x[0] = pressure, x[1] = saturation
```

`SpMat()` stands for a block of zeros.

## solveExplicitPDE

One explicit Euler update:

$$
\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t \mathbf{RHS}
$$

A fifth argument $\alpha$ (for example porosity) divides $\mathbf{RHS}$ cell by cell. Then `createCellVariable` reapplies `cellBoundary` so ghosts satisfy BC before the next flux evaluation.

## Complete steady diffusion example

```cpp
using namespace CFVTool;

auto m  = createMesh1D(20, 50.0);
auto BC = createBC(m.MS);
BC.Left.A(0,0)  = 0; BC.Left.B(0,0)  = 1; BC.Left.C(0,0)  = 1;
BC.Right.A(0,0) = 0; BC.Right.B(0,0) = 1; BC.Right.C(0,0) = 0;

auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
auto bc    = boundaryCondition(BC);
SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
auto phi = solvePDE(m.MS, Mtotal, std::get<1>(bc));
exportVtu(m.MS, phi, "output/diffusion.vtu");
```

## Transient implicit step

```cpp
double dt = 0.001;
auto phi_old = createCellVariable(m.MS, 0.0);
auto mt = transientTerm(phi_old, dt);
auto bc = boundaryCondition(BC);
// dphi/dt = div(D grad phi)  ->  (M_transient - M_diffusion) phi = b
SpMat Mtotal = std::get<0>(mt) - diffusionTerm(Dface) + std::get<0>(bc);
VectorXd b = std::get<1>(bc) + std::get<1>(mt);
auto phi_new = solvePDE(m.MS, Mtotal, b);
```

## Convection–diffusion

```cpp
auto u = createFaceVariable(m.MS, 0.5);
// div(u phi) = div(D grad phi)  ->  (M_convection - M_diffusion) phi = b
SpMat Mtotal = convectionTerm(u) - diffusionTerm(Dface) + std::get<0>(bc);
auto phi = solvePDE(m.MS, Mtotal, std::get<1>(bc));
```

## Pipeline diagram

```
createMesh*  -->  MeshStructure
       |
createBC     -->  BoundaryCondition  (set A,B,C)
       |
createCellVariable / harmonicMean / createFaceVariable
       |
diffusionTerm / convectionTerm / transientTerm / source terms
       |
boundaryCondition  -->  (M_bc, b_bc)
       |
M = sum of SpMat pieces,  b = sum of vectors
       |
solvePDE  -->  CellVariable
       |
exportVtu  -->  ParaView
```

## Examples

The programs in `Examples/` mirror the examples in `matlab/Examples/`. Each writes its results to `output/`. Most check their result against an exact solution and return an error code if it is wrong, so CTest notices. Run via CTest or directly from `build/Examples/Release/`.

The two-phase flow programs hold several cases. They take the case and the fraction of the simulated time as arguments, for example `two_phase_implicit heterogeneous 0.1`; the start of each source file lists the cases. Full runs take up to several minutes or more, so CTest runs only the first part. `Examples/two_phase_flow.hpp` has the two solution methods: `impesStep` (implicit pressure, explicit saturation) and `implicitStep` (both equations together with Newton iterations).

## Testing

| Layer | File |
|-------|------|
| Mesh | `Tests/test_mesh.cpp` |
| BC gold matrices | `Tests/test_boundary_*.cpp` |
| Diffusion stencil | `Tests/test_diffusion.cpp` |
| Full solve | `Tests/test_solver.cpp` |
| Multi-geometry loop | `Tests/integration_uniform_test.cpp` |
| Field arithmetic, integrals, variable coefficients | `Tests/test_field_operations.cpp` |
| Block systems, scaling, iterative solver, Rhie-Chow | `Tests/test_coupled_systems.cpp` |
| Relative permeability, capillary pressure | `Tests/test_two_phase_flow.cpp` |
| Random permeability | `Tests/test_random_field.cpp` |
