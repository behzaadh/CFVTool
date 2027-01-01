# Solvers and End-to-End Pipeline {#solvers_and_pipeline}

## Linear system

After discretization the discrete problem is

\f[
\mathbf{M}\,\boldsymbol{\phi} = \mathbf{b}
\f]

where \(\boldsymbol{\phi}\) includes ghost-cell unknowns. `solvePDE` (`solvers/SolvePDE.cpp`) computes \(\boldsymbol{\phi}\) and wraps it in a `CellVariable`.

## solvePDE algorithm

1. Scale rows and columns to a largest entry of 1, so that equations with very small coefficients are not mistaken for empty ones.
2. `Eigen::SparseLU` factorization and back-substitution.
3. If the matrix is singular and has fewer than 500 rows, use a dense orthogonal decomposition instead. This gives a least-squares solution, for example for a closed domain without a time term.
4. Map solution vector back to `(Nx+2)×(Ny+2)` layout (or 3D flat vector).
5. Return `CellVariable(mesh, phival)`.

A failed solve throws `std::runtime_error`. Catch it in a Newton loop to retry with a smaller time step.

For repeated transient steps with fixed mesh and coefficients, factorize once outside and reuse the solver (future optimization).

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

\f[
\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t\,\mathbf{RHS}
\f]

A fifth argument \(\alpha\) (for example porosity) divides \(\mathbf{RHS}\) cell by cell. Then `createCellVariable` reapplies `cellBoundary` so ghosts satisfy BC before the next flux evaluation.

## Complete steady diffusion example

```cpp
using namespace CFVTool;

auto m  = createMesh1D(20, 50.0);
auto BC = createBC(m.MS);
BC.Left.B(0,0)  = 1; BC.Left.C(0,0)  = 1;
BC.Right.B(0,0) = 1; BC.Right.C(0,0) = 0;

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
SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc) + std::get<0>(mt);
VectorXd b = std::get<1>(bc) + std::get<1>(mt);
auto phi_new = solvePDE(m.MS, Mtotal, b);
```

## Convection–diffusion

```cpp
auto u = createFaceVariable(m.MS, 0.5);
SpMat Mtotal = diffusionTerm(Dface) + convectionTerm(u) + std::get<0>(bc);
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

The programs in `Examples/` mirror the examples in `matlab/Examples/`. Each writes its results to `output/`. Run via CTest or directly from `build/Examples/Release/`.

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
| Block systems, scaling, Rhie-Chow | `Tests/test_coupled_systems.cpp` |
| Relative permeability, capillary pressure | `Tests/test_two_phase_flow.cpp` |
| Random permeability | `Tests/test_random_field.cpp` |
