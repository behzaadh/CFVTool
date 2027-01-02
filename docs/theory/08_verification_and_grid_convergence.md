# 8. Verification, Validation & Grid Independence

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 10 & Appendix A*. For the accuracy of finite volume schemes, see also *Moukalled et al. (2016), Sections 5.4 and 5.6*.
- Distinguish **Verification** (*"Are we solving the equations right?"*) from **Validation** (*"Are we solving the right equations?"*).
- Perform a quantitative **grid convergence study** to measure the observed order of accuracy $p$ on a log–log error plot.
- Understand how CFVTool verifies itself using analytical solutions (`Examples/analytical.hpp`) and reference matrices from MATLAB (`Tests/*.mtx`).
:::

## Verification vs. Validation

A colorful contour plot does not show that a simulation is right. Before you trust it, make two different checks (*Versteeg & Malalasekera, Section 10.5*):

| Question | Formal Term | How You Check It in CFVTool |
|---|---|---|
| *"Are we solving the PDE math correctly without coding or discretization bugs?"* | **Verification** | Compare against exact analytical solutions (`erf`, `cosh`, exponential), check global conservation (`domainInt`), measure the order of accuracy by refining the mesh, compare with a highly accurate numerical solution such as Ghia et al. (1982) for the lid-driven cavity. |
| *"Does our PDE model actually match laboratory / field physics?"* | **Validation** | Compare with **measurements**, for example from a core-flooding experiment, and take their uncertainty into account. CFVTool contains no experimental data, so this step is yours. |

:::{important}
**A benchmark is not a validation.** The data of Ghia et al. (1982) are themselves the result of a simulation. Agreement with them shows that two codes solve the Navier–Stokes equations in the same way (*verification*), not that the equations describe a real cavity (*validation*).
:::

## Measuring the Order of Accuracy ($p$)

By Taylor series expansion (*Versteeg Appendix A*), the discretization error $E(\Delta x)$ of a $p$-th order scheme behaves asymptotically as:

$$
E(\Delta x) = \|\phi_{\text{num}} - \phi_{\text{exact}}\| \approx C\,(\Delta x)^p
\;\;\Longrightarrow\;\;
\log E = \log C + p\,\log(\Delta x)
$$

Plotting error vs. $\Delta x$ on a **log–log plot** yields a straight line whose slope equals the formal order of accuracy $p$:
- **1st-order Upwind (`convectionUpwindTerm`)**: slope $p = 1$ (halving $\Delta x$ halves the error).
- **2nd-order Central Differencing (`diffusionTerm`, `convectionTerm`)**: slope $p = 2$ (halving $\Delta x$ cuts the error by **$4\times$**).

Given two grids with widths $\Delta x_1$ and $\Delta x_2 = \Delta x_1 / 2$, the observed order of accuracy is:

$$
p_{\text{obs}} = \frac{\log\!\left(E(\Delta x_1) / E(\Delta x_2)\right)}{\log(\Delta x_1 / \Delta x_2)}
$$

:::{figure} ../figures/fig_20_grid_convergence_order.png
:name: fig-grid-convergence
:width: 100%

**Systematic grid convergence verification** on 1D steady convection–diffusion ($Pe_L = 10$), calculated with CFVTool: (a) Upwind profiles steadily approach the exact exponential curve as $N$ grows from $5 \to 80$; (b) Log–log $L_2$ error vs. cell width $\Delta x$ shows a slope close to $p = 1$ for `convectionUpwindTerm` on fine meshes and $p = 2$ for `convectionTerm` + `diffusionTerm`.
:::

## Grid Independence Without an Exact Solution (Roache's GCI)

For complex 2D/3D engineering problems where no closed-form exact solution exists, run your simulation on **three systematically refined grids** (coarse $h_3$, medium $h_2$, fine $h_1$ with refinement ratio $r = h_3 / h_2 = h_2 / h_1$, for example $2$) and compare one important result $f$ (for example mean heat flux, breakthrough time, or peak velocity on a centerline):

1. Calculate the **observed order of accuracy** from all three grids (*Versteeg & Malalasekera, Eq. 10.9*):
   $$
   p = \frac{\ln\!\left(\dfrac{f_3 - f_2}{f_2 - f_1}\right)}{\ln r}
   $$
   It should be close to the formal order of your scheme (1 for upwind, 2 for central differences). If it is not, or if $f_3 - f_2$ and $f_2 - f_1$ have different signs, the grids are still too coarse for this estimate.
2. Calculate the **Grid Convergence Index (GCI)**, an estimate of the relative error on the fine grid, with this $p$ (*Eq. 10.8, here relative to $f_1$*):
   $$
   \mathrm{GCI}_{\text{fine}} = \frac{F_s\,|f_1 - f_2| / |f_1|}{r^p - 1}, \qquad F_s = 1.25
   $$
3. If $\mathrm{GCI}_{\text{fine}}$ is below the error that you can accept (for example $1\%$), the result is **grid-independent** for your purpose.

The safety factor $F_s = 1.25$ is only for three grids with the observed order. With two grids you must assume the formal order, and the book recommends $F_s = 3$.

## How CFVTool Automates Verification (`ctest`)

CFVTool ships with two kinds of automated tests (`Tests/` and `Examples/`):

1. **Unit Tests (`Tests/`)**: compare the boundary condition matrices of 2D Cartesian and radial meshes with reference matrices from MATLAB `FVTool` (`Tests/*.mtx`, relative tolerance $10^{-10}$), and test the 9 coordinate systems, flux limiters, field arithmetic, harmonic averaging, Rhie–Chow, and block solvers.
2. **Analytical & Benchmark Examples (`Examples/`)**: Almost every example checks its computed field against an analytical or published solution via `Examples/analytical.hpp` and returns a non-zero exit code if the error exceeds tolerance.

Run the entire verification suite with a single command:

```bash
ctest --test-dir build -C Release --output-on-failure
# Or run only the fast unit tests:
ctest --test-dir build -C Release -L unit
```
