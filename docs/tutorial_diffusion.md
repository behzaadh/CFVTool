# Diffusion tutorial

Step-by-step walkthrough of the first part of `Examples/diffusion_tutorial_1d`. The second part of that program solves the same problem in time, as MATLAB `diffusiontutorial.m` does.

## Problem

Steady 1D diffusion on $[0, L]$ with $D=1$, $\phi(0)=1$, $\phi(L)=0$.

$$
-\frac{d}{dx}\left(D\frac{d\phi}{dx}\right) = 0
$$

Analytic solution: $\phi(x) = 1 - x/L$.

## Step 1 — Mesh

```cpp
auto m = createMesh1D(20, 50.0);  // 20 cells, length 50
```

`m.MS` holds `Dims=(20,1,1)`, uniform `Cellsize`, center/face coordinates.

## Step 2 — Boundary conditions

```cpp
auto BC = createBC(m.MS);
BC.Left.A(0,0)  = 0; BC.Left.B(0,0)  = 1; BC.Left.C(0,0)  = 1;
BC.Right.A(0,0) = 0; BC.Right.B(0,0) = 1; BC.Right.C(0,0) = 0;
```

Robin form with $A=0, B=1, C=\phi_{\mathrm{wall}}$ → Dirichlet.

## Step 3 — Diffusivity on faces

```cpp
auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
```

Constant $D$ → all face values 1.

## Step 4 — Assemble and solve

```cpp
auto bc = boundaryCondition(BC);
SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
auto phi = solvePDE(m.MS, Mtotal, std::get<1>(bc));
```

## Step 5 — Visualize

```cpp
exportVtu(m.MS, phi, "output/diffusion_tutorial_1d.vtu");
```

Open in ParaView ([Visualization with VTK XML](visualization.md)).

## What happens inside `diffusionTerm` (1D)

For each interior cell $i=1\ldots N_x$, a tridiagonal row is added — see [Discretization Operators](discretization_operators.md). Ghost cells couple through the same stencil; `boundaryCondition1D` overwrites ghost rows to enforce Dirichlet data.

## Next steps

- 2D/3D: `createMesh2D`, `diffusion_tutorial_2d` example
- Transient: add `transientTerm` — second part of `diffusion_tutorial_1d`; without a linear system: `diffusion_explicit`
- Fields that depend on the position: `variables_in_space` example; variable permeability: `convection_diffusion_2d`
- Convection: `convection_diffusion_1d` and `convection_diffusion_transient_1d` examples
- Transient validation vs analytics: `heat_transfer_1d` (erf solution) and `diffusion_1d_spherical_transient` (mass conservation) examples

Full theory: [Finite Volume Fundamentals](fv_fundamentals.md).
