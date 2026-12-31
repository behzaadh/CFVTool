# Solvers and End-to-End Pipeline {#solvers_and_pipeline}

## Linear system

After discretization the discrete problem is

\f[
\mathbf{M}\,\boldsymbol{\phi} = \mathbf{b}
\f]

where \(\boldsymbol{\phi}\) includes ghost-cell unknowns. `solvePDE` (`solvers/SolvePDE.cpp`) computes \(\boldsymbol{\phi}\) and wraps it in a `CellVariable`.

## solvePDE algorithm

1. If `M.rows() < 500`: convert to dense and solve with column-pivoted QR (robust for small tutorial grids).
2. Else: `Eigen::SparseLU` factorization and back-substitution.
3. Map solution vector back to `(Nx+2)×(Ny+2)` layout (or 3D flat vector).
4. Return `CellVariable(mesh, phival)`.

For repeated transient steps with fixed mesh and coefficients, factorize once outside and reuse the solver (future optimization).

## solveExplicitPDE

One explicit Euler update:

\f[
\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t\,\mathbf{RHS}
\f]

Then `createCellVariable` reapplies `cellBoundary` so ghosts satisfy BC before the next flux evaluation.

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

Fifteen tutorials in `Examples/` mirror `matlab/Examples/Tutorial/`. Each writes VTK XML to `output/`. Run via CTest or directly from `build/Examples/Release/`.

## Testing

| Layer | File |
|-------|------|
| Mesh | `Tests/test_mesh.cpp` |
| BC gold matrices | `Tests/test_boundary_*.cpp` |
| Diffusion stencil | `Tests/test_diffusion.cpp` |
| Full solve | `Tests/test_solver.cpp` |
| Multi-geometry loop | `Tests/integration_uniform_test.cpp` |
