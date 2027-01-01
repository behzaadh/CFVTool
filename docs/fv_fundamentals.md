# Finite Volume Fundamentals

This chapter explains the mathematical ideas behind CFVTool. Every function in `src/` implements one step of the pipeline described here.

## Conservation law in integral form

Consider a scalar $\phi$ (temperature, concentration, pressure, …) in a domain $\Omega$. The general transport equation is:

$$
\alpha \frac{\partial\phi}{\partial t} +
\nabla\cdot(\mathbf{u} \phi) +
\nabla\cdot(-\mathcal{D}\nabla\phi) +
\beta \phi + \gamma = 0
$$

| Symbol | Physical meaning | CFVTool API |
|--------|------------------|-------------|
| $\alpha$ | Transient coefficient | `transientTerm(phi, dt, alfa)` |
| $\mathbf{u}$ | Face velocity [m/s] | `FaceVariable` + `convectionTerm` |
| $\mathcal{D}$ | Diffusivity on faces | `harmonicMean` + `diffusionTerm` |
| $\beta$ | Linear source | `linearSourceTerm` |
| $\gamma$ | Constant source | `constantSourceTerm` |

## Control volume balance

Partition $\Omega$ into non-overlapping control volumes (cells) $V_P$. Integrate the PDE over $V_P$ and apply the divergence theorem:

$$
\alpha \frac{\partial}{\partial t}\int_{V_P}\phi\thinspace dV +
\sum_f (\mathbf{u}\phi)_f \cdot \mathbf{A}_f +
\sum_f (-\mathcal{D}\nabla\phi)_f \cdot \mathbf{A}_f +
\int_{V_P}(\beta\phi + \gamma)\thinspace dV = 0
$$

On a structured Cartesian grid the face fluxes reduce to differences along $x$, $y$, $z$. CFVTool stores **one unknown per cell** plus **ghost cells** at boundaries for stencil access.

## Semi-discrete system

Collect all cell values (including ghosts) in vector $\boldsymbol{\phi}$. Each operator returns a sparse matrix that acts on $\boldsymbol{\phi}$:

$$
\mathbf{M} \boldsymbol{\phi} = \mathbf{b}
$$

The total system is assembled additively:

$$
\mathbf{M} = \mathbf{M}_{\mathrm{diff}} + \mathbf{M}_{\mathrm{conv}} + \mathbf{M}_{\mathrm{trans}} + \mathbf{M}_{\mathrm{src}} + \mathbf{M}_{\mathrm{bc}}
$$

$$
\mathbf{b} = \mathbf{b}_{\mathrm{bc}} + \mathbf{b}_{\mathrm{src}} + \mathbf{b}_{\mathrm{trans}}
$$

```cpp
SpMat Mtotal = diffusionTerm(Dface) + convectionTerm(uface)
             + std::get<0>(transientTerm(phi, dt))
             + std::get<0>(boundaryCondition(BC));
VectorXd b = std::get<1>(boundaryCondition(BC)) + ...;
auto phi = solvePDE(mesh, Mtotal, b);
```

See [Discretization Operators](discretization_operators.md) for stencil formulas and [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) for the linear solve.

## Steady vs transient

**Steady state** ($\alpha=0$): omit `transientTerm`. Solve once with `solvePDE`.

**Transient implicit Euler** ($\alpha\partial_t\phi \approx \alpha(\phi^{n+1}-\phi^n)/\Delta t$):

$$
\left(\mathbf{M}_{\mathrm{diff}}+\mathbf{M}_{\mathrm{conv}}+\frac{\alpha}{\Delta t}\mathbf{M}_{\mathrm{vol}}+\mathbf{M}_{\mathrm{bc}}\right)\boldsymbol{\phi}^{n+1}
= \frac{\alpha}{\Delta t}\mathbf{M}_{\mathrm{vol}}\boldsymbol{\phi}^{n} + \mathbf{b}
$$

`transientTerm` adds $\alpha/\Delta t$ to the diagonal and moves the old value to the RHS.

**Explicit step**: `solveExplicitPDE` implements $\boldsymbol{\phi}^{n+1} = \boldsymbol{\phi}^{n} + \Delta t \mathbf{RHS}$ then refreshes ghost cells.

## Why face values?

Diffusion and convection fluxes are naturally evaluated **on cell faces**. CFVTool uses:

- `CellVariable` — $\phi_P$ at cell centers (with ghost layer)
- `FaceVariable` — $D_f$, $u_f$ on faces (`Xvalue`, `Yvalue`, `Zvalue`)

For variable diffusivity, cell values are harmonically averaged to faces (`harmonicMean`) so that flux continuity is preserved across material interfaces.

## Curvilinear geometries

The same integral balance holds in cylindrical, spherical, and polar coordinates; only face areas and volumes change. The `MeshStructure::Dimension` tag selects the metric factors in `internal::GridGeometry`, which all operators share. See [Mesh geometry tags](mesh_types.md).

## Reading order

1. [Mesh and Indexing](mesh_and_indexing.md) — grid layout and linear indexing
2. [Field Variables and Averaging](fields.md) — `CellVariable` / `FaceVariable`
3. [Boundary Conditions](boundary_conditions.md) — Robin form and ghost cells
4. [Discretization Operators](discretization_operators.md) — per-term discretization
5. [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) — `solvePDE` workflow
6. [Diffusion tutorial](tutorial_diffusion.md) — minimal working example
