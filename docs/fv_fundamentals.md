# Finite Volume Fundamentals {#fv_fundamentals}

This chapter explains the mathematical ideas behind CFVTool. Every function in `src/` implements one step of the pipeline described here.

## Conservation law in integral form

Consider a scalar \(\phi\) (temperature, concentration, pressure, …) in a domain \(\Omega\). The general transport equation is:

\f[
\alpha \frac{\partial\phi}{\partial t}
+ \nabla\cdot(\mathbf{u}\,\phi)
+ \nabla\cdot(-\mathcal{D}\nabla\phi)
+ \beta\,\phi + \gamma = 0
\f]

| Symbol | Physical meaning | CFVTool API |
|--------|------------------|-------------|
| \(\alpha\) | Transient coefficient | `transientTerm(phi, dt, alfa)` |
| \(\mathbf{u}\) | Face velocity [m/s] | `FaceVariable` + `convectionTerm` |
| \(\mathcal{D}\) | Diffusivity on faces | `harmonicMean` + `diffusionTerm` |
| \(\beta\) | Linear source | `linearSourceTerm` |
| \(\gamma\) | Constant source | `constantSourceTerm` |

## Control volume balance

Partition \(\Omega\) into non-overlapping control volumes (cells) \(V_P\). Integrate the PDE over \(V_P\) and apply the divergence theorem:

\f[
\alpha \frac{\partial}{\partial t}\int_{V_P}\phi\,dV
+ \sum_f (\mathbf{u}\phi)_f \cdot \mathbf{A}_f
+ \sum_f (-\mathcal{D}\nabla\phi)_f \cdot \mathbf{A}_f
+ \int_{V_P}(\beta\phi + \gamma)\,dV = 0
\f]

On a structured Cartesian grid the face fluxes reduce to differences along \(x\), \(y\), \(z\). CFVTool stores **one unknown per cell** plus **ghost cells** at boundaries for stencil access.

## Semi-discrete system

Collect all cell values (including ghosts) in vector \(\boldsymbol{\phi}\). Each operator returns a sparse matrix that acts on \(\boldsymbol{\phi}\):

\f[
\mathbf{M}\,\boldsymbol{\phi} = \mathbf{b}
\f]

The total system is assembled additively:

\f[
\mathbf{M} = \mathbf{M}_{\mathrm{diff}} + \mathbf{M}_{\mathrm{conv}} + \mathbf{M}_{\mathrm{trans}} + \mathbf{M}_{\mathrm{src}} + \mathbf{M}_{\mathrm{bc}}
\f]

\f[
\mathbf{b} = \mathbf{b}_{\mathrm{bc}} + \mathbf{b}_{\mathrm{src}} + \mathbf{b}_{\mathrm{trans}}
\f]

```cpp
SpMat Mtotal = diffusionTerm(Dface) + convectionTerm(uface)
             + std::get<0>(transientTerm(phi, dt))
             + std::get<0>(boundaryCondition(BC));
VectorXd b = std::get<1>(boundaryCondition(BC)) + ...;
auto phi = solvePDE(mesh, Mtotal, b);
```

See @ref discretization_operators for stencil formulas and @ref solvers_and_pipeline for the linear solve.

## Steady vs transient

**Steady state** (\(\alpha=0\)): omit `transientTerm`. Solve once with `solvePDE`.

**Transient implicit Euler** (\(\alpha\partial_t\phi \approx \alpha(\phi^{n+1}-\phi^n)/\Delta t\)):

\f[
\left(\mathbf{M}_{\mathrm{diff}}+\mathbf{M}_{\mathrm{conv}}+\frac{\alpha}{\Delta t}\mathbf{M}_{\mathrm{vol}}+\mathbf{M}_{\mathrm{bc}}\right)\boldsymbol{\phi}^{n+1}
= \frac{\alpha}{\Delta t}\mathbf{M}_{\mathrm{vol}}\boldsymbol{\phi}^{n} + \mathbf{b}
\f]

`transientTerm` adds \(\alpha/\Delta t\) to the diagonal and moves the old value to the RHS.

**Explicit step**: `solveExplicitPDE` implements \(\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t\,\mathbf{RHS}\) then refreshes ghost cells.

## Why face values?

Diffusion and convection fluxes are naturally evaluated **on cell faces**. CFVTool uses:

- `CellVariable` — \(\phi_P\) at cell centers (with ghost layer)
- `FaceVariable` — \(D_f\), \(u_f\) on faces (`Xvalue`, `Yvalue`, `Zvalue`)

For variable diffusivity, cell values are harmonically averaged to faces (`harmonicMean`) so that flux continuity is preserved across material interfaces.

## Curvilinear geometries

The same integral balance holds in cylindrical, spherical, and polar coordinates; only face areas and volumes change. The `MeshStructure::Dimension` tag selects metric factors inside `diffusionTermCylindrical1D`, `diffusionTermSpherical1D`, etc. See @ref mesh_types.

## Reading order

1. @ref mesh_and_indexing — grid layout and linear indexing
2. @ref fields — `CellVariable` / `FaceVariable`
3. @ref boundary_conditions — Robin form and ghost cells
4. @ref discretization_operators — per-term discretization
5. @ref solvers_and_pipeline — `solvePDE` workflow
6. @ref tutorial_diffusion — minimal working example
