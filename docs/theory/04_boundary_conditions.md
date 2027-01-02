# 4. Boundary Conditions & Ghost-Cell Enforcement

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapters 4 & 9*. For more depth, see *Moukalled et al. (2016), Sections 5.3 and 8.3*.
- Use CFVTool's **unified Robin boundary condition** $A\,\frac{\partial\phi}{\partial n_{\text{axis}}} + B\,\phi = C$.
- Avoid the most common mistake: understand the **axis-direction sign convention** on `Left`/`Bottom`/`Back` vs. `Right`/`Top`/`Front`.
- Derive the exact ghost-cell linear equations assembled by `boundaryCondition(BC)` and `cellBoundary(phi, BC)`.
- Understand periodic boundaries and why pure Neumann systems are singular.
:::

## One Equation for Every Boundary Type

In CFVTool, every non-periodic face on the boundary of a 1D, 2D, or 3D mesh satisfies the **general Robin form**:

$$
A \frac{\partial \phi}{\partial x} + B\,\phi = C
$$

*(with $\partial/\partial y$ on `Bottom`/`Top`, $\partial/\partial z$ on `Back`/`Front`, and the matching curvilinear coordinate derivative on cylindrical/polar/spherical meshes).*

By choosing the three numbers $(A, B, C)$, you can represent every boundary condition in this table:

| Physical Boundary | $A$ | $B$ | $C$ | Physical Meaning |
|---|---|---|---|---|
| **Dirichlet** (fixed value) | $0$ | $1$ | $\phi_{\text{wall}}$ | Known wall temperature $T_w$ or inlet concentration $c_{\text{in}}$ |
| **Neumann** (insulated / zero flux) | $1$ | $0$ | $0$ | Symmetry plane or insulated wall (default from `createBC(mesh)`) |
| **Neumann** (fixed heat flux $q_w$ entering from left) | $k$ | $0$ | $-q_w$ | Fourier's law $-k\,\partial T/\partial x = q_w$ |
| **Robin** (convective cooling on `Right`/`Top`/`Front`) | $+k/h$ | $1$ | $T_\infty$ | $-k\,\partial T/\partial n = h(T - T_\infty)$ |
| **Robin** (convective cooling on `Left`/`Bottom`/`Back`) | $-k/h$ | $1$ | $T_\infty$ | $+k\,\partial T/\partial x = h(T - T_\infty)$ |
| **Periodic** (cyclic wrap-around) | — | — | — | Set `BC.Left.Periodic = true; BC.Right.Periodic = true;` |

:::{warning}
**Watch the Axis Sign on Left / Bottom / Back**
The derivative in $A\,\frac{\partial\phi}{\partial x} + B\phi = C$ always points in the **positive coordinate direction** ($+x, +y, +z$), **not** the outward normal $\mathbf{n}$.
- On `Right`, `Top`, and `Front`, the outward normal points in the $+x, +y, +z$ direction, so convective heat loss $-k\frac{\partial T}{\partial x} = h(T - T_\infty)$ rearranges to $(+k/h)\frac{\partial T}{\partial x} + T = T_\infty$ $\Rightarrow$ $A = +k/h$.
- On `Left`, `Bottom`, and `Back`, the outward normal points in the $-x, -y, -z$ direction, so convective heat loss $+k\frac{\partial T}{\partial x} = h(T - T_\infty)$ rearranges to $(-k/h)\frac{\partial T}{\partial x} + T = T_\infty$ $\Rightarrow$ $A = -k/h$.

Check `Examples/heat_conduction_fin.cpp` to see this exact sign flip in action (`Right` and `Top` use $+k/h$, while `Bottom` uses $-k/h$).
:::

:::{figure} ../figures/fig_10_boundary_ghost_cells.png
:name: fig-bc-ghost-cells
:width: 100%

**How ghost cells enforce all four boundary condition types in CFVTool:** (a) Dirichlet linear reflection around $\phi_w$; (b) Neumann slope projection; (c) Robin convective cooling showing why `Left`/`Bottom`/`Back` carry $A = -k/h$ while `Right`/`Top`/`Front` carry $A = +k/h$; (d) Periodic wrap-around copying the opposite interior cell.
:::

## Ghost-Cell Algebraic Derivation

Consider the **left boundary** at $x = 0$, lying midway between ghost cell `0` and first interior cell `1` (both of width $\Delta x_1$):

$$
\left.\frac{\partial \phi}{\partial x}\right|_{x=0} \approx \frac{\phi_1 - \phi_0}{\Delta x_1},
\qquad
\phi\big|_{x=0} \approx \frac{\phi_0 + \phi_1}{2}
$$

Substituting these centered approximations into $A_L \frac{\partial\phi}{\partial x} + B_L \phi = C_L$:

$$
A_L \frac{\phi_1 - \phi_0}{\Delta x_1} + B_L \frac{\phi_0 + \phi_1}{2} = C_L
$$

1. **For explicit ghost padding (`cellBoundary` in `src/fields/FieldVariables.cpp`)**, solve directly for $\phi_0$:
   $$
   \phi_0 = \frac{C_L - \phi_1 \!\left(\frac{B_L}{2} + \frac{A_L}{\Delta x_1}\right)}{\frac{B_L}{2} - \frac{A_L}{\Delta x_1}}
   $$
2. **For implicit matrix assembly (`boundaryCondition` in `src/boundary/BoundaryCondition.cpp`)**, negate the row (so the diagonal stays positive when $A_L > 0, B_L = 0$) and insert into row `0` of $\mathbf{M}_{\text{bc}}$ and $\mathbf{b}_{\text{bc}}$:
   $$
   \left(-\frac{B_L}{2} + \frac{A_L}{\Delta x_1}\right)\phi_0
   + \left(-\frac{B_L}{2} - \frac{A_L}{\Delta x_1}\right)\phi_1
   = -C_L
   $$

At the **right boundary** (row `Nx + 1`, between interior cell `Nx` and ghost cell `Nx + 1`):

$$
\left(\frac{B_R}{2} - \frac{A_R}{\Delta x_N}\right)\phi_{N_x}
+ \left(\frac{B_R}{2} + \frac{A_R}{\Delta x_N}\right)\phi_{N_x+1}
= C_R
$$

:::{figure} ../figures/fig_11_bc_matrix_anatomy.png
:name: fig-bc-matrix-anatomy
:width: 100%

**Anatomy of the assembled linear system $\mathbf{M}\boldsymbol{\phi} = \mathbf{b}$ for $N_x = 4$:** Interior rows (`1..4`) come solely from the PDE operators (`diffusionTerm`, `convectionTerm`, `transientTerm`), while ghost rows (`0` and `5`) come solely from `boundaryCondition(BC)`. Because their row sets are disjoint, combining them is a single sparse matrix addition `M = M_op + M_bc`.
:::

## Array Sizes & Spatially Varying BCs

`createBC(mesh)` initializes `A = 1`, `B = 0`, `C = 0` with the exact dimensions required for each face:

| Boundary Side | 1D Size | 2D Size | 3D Size |
|---|---|---|---|
| `Left`, `Right` | $1 \times 1$ | $N_y \times 1$ | $N_y \times N_z$ |
| `Bottom`, `Top` | — | $N_x \times 1$ | $N_x \times N_z$ |
| `Back`, `Front` | — | — | $N_x \times N_y$ |

Because `A`, `B`, and `C` are Eigen matrices with one entry per boundary face, you can set **piecewise or spatially varying BCs**, for example heating only the first half of the outer arc in `Examples/diffusion_radial_2d.cpp`, or pinning pressure at a single bottom face in `Examples/lid_driven_cavity.cpp`:

```cpp
// Pin pressure at ONE boundary face (a pure Neumann problem is singular)
BoundaryCondition P_BC = createBC(mesh); // zero gradient everywhere
P_BC.Bottom.A(N / 2, 0) = 0.0;
P_BC.Bottom.B(N / 2, 0) = 1.0;
P_BC.Bottom.C(N / 2, 0) = 0.0;
```

:::{tip}
Always use `.setConstant(val)`, `.setZero()`, or `.setOnes()` when setting an entire boundary side—never assign a scalar or resize the matrix, because `boundaryCondition()` validates dimensions and throws `std::invalid_argument` if a boundary array has the wrong size.
:::

:::{dropdown} Student Self-Check: Dirichlet Ghost Reflection
Suppose a 1D left wall has Dirichlet temperature $T_w = 100^\circ\text{C}$ ($A_L = 0, B_L = 1, C_L = 100$) and the first interior cell has $T_1 = 120^\circ\text{C}$. What value does `cellBoundary` assign to ghost cell $T_0$, and what is the linearly interpolated wall value $\frac{1}{2}(T_0 + T_1)$?

**Answer:**
$T_0 = \frac{100 - 120(1/2)}{1/2} = 2(100) - 120 = 80^\circ\text{C}$.
Then $\frac{1}{2}(T_0 + T_1) = \frac{1}{2}(80 + 120) = 100^\circ\text{C}$ — exact at the wall.
:::
