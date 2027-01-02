# Tutorial 1: Steady & Transient 1D Diffusion

This tutorial walks step by step through [`Examples/diffusion_tutorial_1d.cpp`](https://github.com/behzaadh/CFVTool/blob/main/Examples/diffusion_tutorial_1d.cpp), solving both the **steady-state** and **transient** diffusion equations and verifying both against exact analytical solutions.

## Problem Statement

Consider a 1D bar of length $L = 50\text{ m}$ with constant diffusivity $D = 1.0\text{ m}^2/\text{s}$, fixed left boundary $\phi(0) = 1$, and fixed right boundary $\phi(L) = 0$:

1. **Part A (Steady state):**
   $$-\frac{d}{dx}\!\left(D\frac{d\phi}{dx}\right) = 0 \quad\Longrightarrow\quad \phi_{\text{exact}}(x) = 1 - \frac{x}{L}$$
2. **Part B (Transient from $\phi(x,0) = 0$):**
   $$\frac{\partial \phi}{\partial t} - \frac{\partial}{\partial x}\!\left(D\frac{\partial \phi}{\partial x}\right) = 0 \quad\Longrightarrow\quad \phi_{\text{exact}}(x, t) \approx 1 - \operatorname{erf}\!\left(\frac{x}{\sqrt{4 D t}}\right)$$
   *(valid while the diffusing front has not yet reached $x = L$).*

## Annotated C++ Code

```cpp
#include "analytical.hpp"
#include "boundary_helpers.hpp"

int main()
{
    using namespace CFVTool;
    const int Nx = 20;
    const double L = 50.0;
    const double D = 1.0;

    // 1. Uniform 1D mesh (20 interior cells + 2 ghost cells)
    auto m = createMesh1D(Nx, L);

    // 2. Dirichlet boundary conditions: phi(0) = 1, phi(L) = 0
    auto BC = createBC(m.MS);
    setDirichlet(BC.Left, 1.0);
    setDirichlet(BC.Right, 0.0);

    // 3. Harmonic-averaged face diffusivity & spatial operators
    auto Dface = harmonicMean(createCellVariable(m.MS, D));
    const SpMat Mdiff = diffusionTerm(Dface);
    const auto [Mbc, RHSbc] = boundaryCondition(BC);

    // 4. Part A: Steady-state solve
    const auto steady = solvePDE(m.MS, Mdiff + Mbc, RHSbc);
    exportVtu(m.MS, steady, "output/diffusion_tutorial_1d.vtu");
    bool ok = check("steady, largest error",
                    largestError(steady, [&](double x) { return 1.0 - x / L; }),
                    1e-10);

    // 5. Part B: Transient Implicit Euler (1000 steps, dt = 0.1 -> t = 100 s)
    const double dt = 0.1;
    const int steps = 1000;
    auto c = createCellVariable(m.MS, 0.0, &BC);
    for (int n = 0; n < steps; ++n)
    {
        const auto [Mt, RHSt] = transientTerm(c, dt);
        c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
    }
    exportVtu(m.MS, c, "output/diffusion_tutorial_1d_transient.vtu");

    ok &= check("t = 100, largest error",
                largestError(c, [&](double x) { return halfSpace(x, D, steps * dt); }),
                0.005);
    return ok ? 0 : 1;
}
```

## Key Teaching Takeaways

1. **Machine-precision linear profiles:** On Part A, even with only $N_x = 20$ cells, the maximum error is $< 10^{-14}$ because central-difference diffusion is exact for linear functions!
2. **Sign switch in Part B:** Notice Part A writes `Mdiff + Mbc` (since RHS is zero for interior cells), while Part B writes `Mt - Mdiff + Mbc` because `transientTerm` builds $+\partial c / \partial t$ and `diffusionTerm` builds $+\nabla\cdot(D\nabla c)$!
3. **Comparing Implicit vs. Explicit:** Check [Chapter 6](../theory/06_transient_and_time_stepping.md) and `Examples/diffusion_explicit.cpp` to see how explicit stepping behaves on this exact same problem.

:::{figure} ../figures/fig_17_explicit_stability_vs_implicit.png
:width: 100%

**What your transient curve looks like:** Panel (b) shows the implicit Euler FVM profile closely tracking the analytical `erf` solution as heat penetrates into the domain over time, while panel (a) shows why explicit Euler blows up if $\mathrm{Fo} > 0.5$.
:::

## Student Exercises to Try

1. Replace `solvePDE(...)` inside the time loop with a `PDESolver solver;` declared *before* the loop, and print `solver.factorizationCount()` after 1000 steps (it will print **`1`**!).
2. Change `D` to a spatially varying conductivity (e.g., $D = 0.2$ for $x < 25$ and $D = 1.0$ for $x \ge 25$) and compare `harmonicMean` vs. `arithmeticMean` (see `Examples/coupled_domains.cpp` and [Chapter 3: Diffusion & Harmonic Averaging](../theory/03_diffusion_and_averaging.md)).
