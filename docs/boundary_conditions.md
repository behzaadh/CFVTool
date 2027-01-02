# Boundary Conditions

Boundary conditions close the stencil at domain edges. CFVTool uses a **unified Robin form** on every boundary face. Implementation: `boundary/BoundaryCondition.cpp`, API in `cfvtool.h` ([cfvtool_boundary](../src/cfvtool.h)).

## Robin form

Every boundary face has the equation

$$
A \frac{\partial\phi}{\partial x} + B \phi = C
$$

The derivative is taken along the axis of the side: $x$ for `Left` and `Right`, $y$ for `Bottom` and `Top`, $z$ for `Back` and `Front` (on curved meshes, the coordinate in that direction). It points into the domain on `Left`, `Bottom` and `Back`, and out of it on the other sides.

| $A$ | $B$ | $C$ | Type |
|-------|-------|-------|------|
| 0 | 1 | $\phi_{\mathrm{wall}}$ | Dirichlet |
| 1 | 0 | gradient at the wall | Neumann |
| $k/h$ on `Right`, `Top`, `Front`; $-k/h$ on the other sides | 1 | $T_\infty$ | Robin: heat loss $h (T - T_\infty)$ with conductivity $k$ |

Each boundary (`Left`, `Right`, `Top`, `Bottom`, `Back`, `Front`) holds matrices `A`, `B`, `C` with one row per tangential index (e.g. $N_y$ rows on a 2D left edge). `Periodic` toggles periodic coupling.

`createBC(mesh)` creates these arrays in the right size and sets zero gradient on every side ($A=1$, $B=C=0$). You change the coefficients before calling `boundaryCondition`.

Each array needs one value per boundary face:

| Sides | 1D | 2D | 3D |
|-------|----|----|----|
| `Left`, `Right` | $1\times 1$ | $N_y\times 1$ | $N_y\times N_z$ |
| `Bottom`, `Top` | — | $N_x\times 1$ | $N_x\times N_z$ |
| `Back`, `Front` | — | — | $N_x\times N_y$ |

`boundaryCondition` and `cellBoundary` throw `std::invalid_argument` for any other size, also on periodic sides. To give a whole side one value, use `BC.Left.C.setConstant(1.0)`, which keeps the size.

## Dirichlet example (1D)

```cpp
BC.Left.A(0,0)  = 0;
BC.Left.B(0,0)  = 1;
BC.Left.C(0,0)  = 1.0;   // phi = 1 at left
BC.Right.A(0,0) = 0;
BC.Right.B(0,0) = 1;
BC.Right.C(0,0) = 0.0;   // phi = 0 at right
```

## Matrix assembly

`boundaryCondition(BC)` returns `(M_bc, b_bc)` such that the **ghost-cell equations** enforce the Robin relation. For interior cells the diffusion/convection operators already couple to ghosts; `M_bc` modifies rows associated with boundary ghost nodes and fills `b_bc` with $C$ contributions.

### 1D left ghost row

For the left ghost (index 0) the discrete relation mirrors `cellBoundary`:

$$
M_{0,0} = -\frac{B}{2}+\frac{A}{\Delta x_1},\quad
M_{0,1} = -\frac{B}{2}-\frac{A}{\Delta x_1},\quad
b_0 = -C
$$

The right ghost has $B/2+A/\Delta x$ for itself, $B/2-A/\Delta x$ for its neighbour, and $C$ on the right-hand side.

### 2D edges and corners

`boundaryCondition2D` assembles top, bottom, left, right, then **corner cells** where two boundaries meet. Corner scaling uses the maximum of adjacent edge coefficients (`cornerScale2D`) so both constraints are satisfied consistently.

### Radial and 3D variants

- `boundaryConditionRadial2D` — polar metric in $\theta$ derivatives
- `boundaryCondition3D` — six faces
- `boundaryConditionCylindrical3D` — cylindrical metric factors

## Dispatch

```cpp
std::tuple<SpMat, VectorXd> boundaryCondition(const BoundaryCondition& BC);
```

Routes by `BC.Domain.Dimension` to the geometry-specific assembler.

## Pure Neumann caveat

Pure Neumann problems are singular (solution defined up to a constant). Add a Dirichlet point or fix a reference level for uniqueness.

## Relation to gold-file tests

`Tests/boundaryCondition*_BCMatrix.mtx` store MATLAB reference matrices. C++ assembly must match within tolerance $10^{-12}$ for regression tests.
