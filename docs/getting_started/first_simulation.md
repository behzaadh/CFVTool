# Your First Simulation

:::{admonition} Learning Objectives
:class: tip
- Translate a transient convection–diffusion PDE into about 25 lines of C++ using CFVTool.
- Understand why `M = convectionUpwindTerm(u) - diffusionTerm(D) + Mbc` carries a **minus sign** in front of diffusion.
- Interpret the physical balance between convection (translating a front) and diffusion (smoothing it).
:::

## The Physical Problem

Imagine a cold 2D channel of length $L_x = 2.0\text{ m}$ and height $L_y = 1.0\text{ m}$, initially at $\phi(x, y, 0) = 0$. At $t = 0$, a steady rightward flow $u_x = 1.0\text{ m/s}$ begins carrying a hot fluid ($\phi = 1$) in through the left boundary, while heat simultaneously spreads by diffusion ($\mathcal{D} = 0.01\text{ m}^2/\text{s}$). All other walls are insulated (zero gradient).

The governing PDE is:

$$
\frac{\partial \phi}{\partial t} + \nabla \cdot (\mathbf{u}\,\phi) - \nabla \cdot (\mathcal{D}\nabla\phi) = 0
$$

## Complete C++ Program

```cpp
#include "cfvtool.h"
#include <iostream>

int main()
{
    using namespace CFVTool;

    // 1. Create a 100 x 50 structured mesh on [0, 2] x [0, 1]
    const MeshStructure mesh = createMesh2D(100, 50, 2.0, 1.0).MS;

    // 2. Define boundary conditions: zero-gradient everywhere by default,
    //    then set Dirichlet phi = 1 on the left inlet (A*dphi/dx + B*phi = C)
    BoundaryCondition BC = createBC(mesh);
    BC.Left.A.setZero();
    BC.Left.B.setOnes();
    BC.Left.C.setOnes();
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    // 3. Define face velocity u = (1, 0) and face diffusivity D = 0.01
    FaceVariable u = createFaceVariable(mesh, 1.0);
    u.Yvalue.setZero();
    const FaceVariable D = createFaceVariable(mesh, 0.01);

    // 4. Assemble the constant spatial operator: +convection - diffusion + BC
    const SpMat M = convectionUpwindTerm(u) - diffusionTerm(D) + Mbc;

    // 5. March forward 100 implicit Euler time steps (t = 0 -> 1.0 s)
    CellVariable phi = createCellVariable(mesh, 0.0);
    const double dt = 0.01;
    PDESolver solver; // reuses LU factorization since Mt + M is constant
    for (int step = 0; step < 100; ++step)
    {
        const auto [Mt, RHSt] = transientTerm(phi, dt);
        phi = solver.solvePDE(mesh, Mt + M, RHSt + RHSbc);
    }

    // 6. Export to ParaView and inspect mean value
    exportVtu(mesh, phi, "front.vtu");
    std::cout << "Mean interior phi at t = 1.0 s: " << interiorValues(phi).mean() << '\n';
}
```

## Visualizing the Physics

:::{figure} ../figures/fig_23_first_sim_front.png
:name: fig-first-sim-front
:width: 100%

**Result of this program:** (a) $\phi(x, y)$ at $t = 1.0\text{ s}$, with the front near $x = u t = 1.0\text{ m}$; (b) profiles along the channel at three times (solid lines) and the exact solution (dashed lines). Convection moves the front with speed $u$, and diffusion makes it wider. The calculated front is wider than the exact one because of numerical diffusion.
:::

### How large is the numerical diffusion?

First-order schemes act like extra diffusion. For this program, its size is known (see [Chapter 5](../theory/05_convection_diffusion_and_tvd.md)):

| Source | Formula | Value |
|---|---|---|
| `convectionUpwindTerm` | $\frac{1}{2} u\,\Delta x$ | $0.010\text{ m}^2/\text{s}$ |
| implicit Euler steps | $\frac{1}{2} u^2 \Delta t$ | $0.005\text{ m}^2/\text{s}$ |
| **Numerical diffusion** | | $\mathbf{0.015}\text{ m}^2/\text{s}$ |
| Physical diffusion $\mathcal{D}$ | | $0.010\text{ m}^2/\text{s}$ |

The numerical diffusion is 1.5 times the physical one, so the front spreads as if $\mathcal{D}$ were $0.025\text{ m}^2/\text{s}$. This is acceptable in a first example, but not in a real study. Use `convectionTvdTerm`, a finer mesh and smaller time steps to reduce it.

## Line-by-Line Explanation

1. **Mesh (`createMesh2D`)**: Generates $100 \times 50$ interior control volumes **plus one ring of ghost cells** around the domain, yielding $(100+2)\times(50+2) = 5304$ unknowns.
2. **Boundary Conditions (`createBC` & `boundaryCondition`)**: Every side starts as zero-gradient Neumann ($A=1, B=0, C=0$). Setting `Left.A = 0, Left.B = 1, Left.C = 1` enforces $0 \cdot \frac{\partial\phi}{\partial x} + 1 \cdot \phi = 1$ at $x=0$.
3. **Face Variables (`createFaceVariable`)**: Fluxes live on **cell faces**, not cell centers. Setting `u.Yvalue.setZero()` makes the flow purely horizontal.
4. **Sign Convention (`- diffusionTerm(D)`)**:
   :::{warning}
   In CFVTool, `diffusionTerm(D)` discretizes $+\nabla \cdot (\mathcal{D}\nabla\phi)$.
   Therefore, in the equation $\frac{\partial\phi}{\partial t} + \nabla\cdot(\mathbf{u}\phi) - \nabla\cdot(\mathcal{D}\nabla\phi) = 0$, diffusion **must be subtracted**: `Mt + Mconv - Mdiff + Mbc`.
   :::
5. **Reusing Factorizations (`PDESolver`)**: Because the matrix `Mt + M` never changes from step to step, keeping a `PDESolver` object outside the `for` loop factorizes the matrix **once** and makes the program much faster (16 times on a mesh of 300 × 150 cells).
6. **ParaView Output (`exportVtu`)**: Writes a self-contained VTK XML `.vtu` file with ghost cells stripped out—open it in ParaView and click **Apply**.

:::{dropdown} Student Exercise: Check the Cell Peclet Number
For this simulation, $\Delta x = 2.0 / 100 = 0.02\text{ m}$, $u = 1.0\text{ m/s}$, and $\mathcal{D} = 0.01\text{ m}^2/\text{s}$.

1. Compute the cell Peclet number $Pe = \frac{u\,\Delta x}{\mathcal{D}}$.
2. What would happen if you replaced `convectionUpwindTerm(u)` with central differencing `convectionTerm(u)`?

**Answer:**
1. $Pe = \frac{1.0 \times 0.02}{0.01} = 2.0$ — exactly at the limit above which central differencing can oscillate. If you halved the mesh to $N_x = 50$ ($Pe = 4 > 2$), central differencing would show oscillations ("wiggles") near the front.
2. See [Chapter 5: Convection–Diffusion & TVD Schemes](../theory/05_convection_diffusion_and_tvd.md) to explore why this happens and how TVD flux limiters give sharp fronts without wiggles.
:::
