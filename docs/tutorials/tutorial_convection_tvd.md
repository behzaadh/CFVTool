# Tutorial 3: Convection–Diffusion & Periodic TVD Advection

This tutorial connects [Chapter 5](../theory/05_convection_diffusion_and_tvd.md) directly to two classic programs in `Examples/`:
1. [`Examples/convection_diffusion_1d.cpp`](https://github.com/behzaadh/CFVTool/blob/main/Examples/convection_diffusion_1d.cpp) — Steady 1D balance comparing Central Differencing vs. Upwind against the exact exponential solution.
2. [`Examples/convection_tvd.cpp`](https://github.com/behzaadh/CFVTool/blob/main/Examples/convection_tvd.cpp) — Pure advection of a sharp square wave + sine wave around a periodic ring comparing First-Order Upwind against **TVD SUPERBEE**.

## Part A: Steady Convection–Diffusion (`convection_diffusion_1d.cpp`)

Solve $\frac{d}{dx}(u c) = \frac{d}{dx}\!\left(D \frac{dc}{dx}\right)$ on $[0, 1]$ with $u = 10$, $D = 1$, $c(0) = 0$, $c(1) = 1$, and $N_x = 25$ cells ($\Delta x = 0.04 \Rightarrow Pe = u\Delta x / D = 0.4 < 2$):

```cpp
auto m = createMesh1D(25, 1.0);
auto BC = createBC(m.MS);
setDirichlet(BC.Left, 0.0);
setDirichlet(BC.Right, 1.0);

const auto uFace = createFaceVariable(m.MS, 10.0);
const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, 1.0)));
const auto [Mbc, RHSbc] = boundaryCondition(BC);

const auto central = solvePDE(m.MS, convectionTerm(uFace)       - Mdiff + Mbc, RHSbc);
const auto upwind  = solvePDE(m.MS, convectionUpwindTerm(uFace) - Mdiff + Mbc, RHSbc);
```

At $Pe = 0.4 < 2$, **Central Differencing** achieves a max error $< 0.03$, while **Upwind** has a larger error ($\approx 0.09$) due to numerical diffusion. Try reducing `Nx` to `4` ($Pe = 2.5 > 2$) and watch Central Differencing start oscillating just like [Chapter 5: Convection–Diffusion & TVD Schemes](../theory/05_convection_diffusion_and_tvd.md)!

## Part B: Periodic TVD Advection (`convection_tvd.cpp`)

When $D = 0$ ($Pe = \infty$), a square pulse and a sine wave travel around a periodic domain of width $W = 1.0$ at constant speed $u = 0.3$. After one full revolution ($t = W / u$), the exact solution must equal the initial profile!

```cpp
auto m = createMesh1D(500, 1.0);
auto BC = createBC(m.MS);
BC.Left.Periodic  = true;
BC.Right.Periodic = true;

// Build initial profile: a sharp boxcar step + a sine wave packet
// ...
const auto uFace = createFaceVariable(m.MS, 0.3);
const auto [Mbc, RHSbc] = boundaryCondition(BC);
const SpMat Mupwind = convectionUpwindTerm(uFace) + Mbc;

for (int n = 0; n < steps; ++n)
{
    const auto [Mt, RHSt] = transientTerm(tvd, dt);

    // Deferred correction loop: Mconv is the stable upwind matrix,
    // RHSconv holds the explicit TVD anti-diffusive flux correction!
    for (int k = 0; k < 5; ++k)
    {
        const auto [Mconv, RHSconv] = convectionTvdTerm(uFace, tvd, "SUPERBEE");
        tvd = solvePDE(m.MS, Mt + Mconv + Mbc, RHSt + RHSbc + RHSconv);
    }

    // Compare against plain first-order upwind
    upwind = solvePDE(m.MS, Mt + Mupwind,
                      VectorXd(std::get<1>(transientTerm(upwind, dt)) + RHSbc));
}
```

:::{figure} ../figures/fig_15_tvd_advection_test.png
:width: 100%

**Why TVD schemes transform transport modeling:** After one full revolution around the periodic domain, Upwind has melted the sharp square wave into a broad Gaussian bell, while TVD (`VanLeer`, `SUPERBEE`) preserves both the steep discontinuities and the smooth sine peaks with **zero new oscillations** (`min >= -1`, `max <= +1`).
:::

## Student Experiment

In `Examples/convection_tvd.cpp`, change `"SUPERBEE"` to `"MinMod"`, `"VanLeer"`, `"MUSCL"`, and `"Koren"` (all built into `CFVTool::fluxLimiter`). Notice the classic CFD trade-off:
- `"SUPERBEE"` gives the sharpest square step, but slightly squares off the top of the smooth sine wave!
- `"VanLeer"` and `"Koren"` preserve the smooth sine crests cleanly while keeping the square wave crisp.
