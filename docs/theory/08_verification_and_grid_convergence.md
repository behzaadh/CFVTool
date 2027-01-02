# 8. Verification, Validation & Grid Independence

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 10 & Appendix A*:
- Distinguish **Verification** (*"Are we solving the equations right?"*) from **Validation** (*"Are we solving the right equations?"*).
- Perform a quantitative **grid convergence study** to measure the observed order of accuracy $p$ on a log–log error plot.
- Understand how CFVTool verifies itself using analytical solutions (`Examples/analytical.hpp`) and MATLAB gold-file sparse matrices (`Tests/*.mtx`).
:::

## Verification vs. Validation

A colorful contour plot proves nothing by itself! Before trusting any CFD simulation, engineers apply two distinct checks (*Versteeg & Malalasekera, Section 10.3*):

| Question | Formal Term | How You Check It in CFVTool |
|---|---|---|
| *"Are we solving the PDE math correctly without coding or discretization bugs?"* | **Verification** | Compare against exact analytical solutions (`erf`, `cosh`, exponential), check global conservation (`domainInt`), run mesh-refinement order-of-accuracy tests, compare sparse matrices against reference gold files (`Tests/*.mtx`). |
| *"Does our PDE model actually match laboratory / field physics?"* | **Validation** | Compare against benchmark physics datasets—such as Ghia et al. (1982) for the lid-driven cavity or experimental core-flooding data for acidizing & waterflooding. |

## Measuring the Order of Accuracy ($p$)

By Taylor series expansion (*Versteeg Appendix A*), the discretization error $E(\Delta x)$ of a $p$-th order scheme behaves asymptotically as:

$$
E(\Delta x) = \|\phi_{\text{num}} - \phi_{\text{exact}}\| \approx C\,(\Delta x)^p
\;\;\Longrightarrow\;\;
\log E = \log C + p\,\log(\Delta x)
$$

Plotting error vs. $\Delta x$ on a **log–log plot** yields a straight line whose slope equals the formal order of accuracy $p$:
- **1st-order Upwind (`convectionUpwindTerm`)**: slope $p = 1$ (halving $\Delta x$ halves the error).
- **2nd-order Central Differencing (`diffusionTerm`, `convectionTerm`)**: slope $p = 2$ (halving $\Delta x$ cuts the error by **$4\times$**!).

Given two grids with widths $\Delta x_1$ and $\Delta x_2 = \Delta x_1 / 2$, the observed order of accuracy is:

$$
p_{\text{obs}} = \frac{\log\!\left(E(\Delta x_1) / E(\Delta x_2)\right)}{\log(\Delta x_1 / \Delta x_2)}
$$

:::{figure} ../figures/fig_20_grid_convergence_order.png
:name: fig-grid-convergence
:width: 100%

**Systematic grid convergence verification** on 1D steady convection–diffusion ($Pe_L = 10$): (a) Upwind profiles steadily approach the exact exponential curve as $N$ grows from $5 \to 80$; (b) Log–log $L_2$ error vs. cell width $\Delta x$ confirms exact first-order slope $p = 1$ for `convectionUpwindTerm` and exact second-order slope $p = 2$ for `convectionTerm` + `diffusionTerm`.
:::

## Grid Independence Without an Exact Solution (Roache's GCI)

For complex 2D/3D engineering problems where no closed-form exact solution exists, run your simulation on **three systematically refined grids** (coarse $h_3$, medium $h_2$, fine $h_1$ with refinement ratio $r = h_2 / h_1 = 2$) and monitor a key integral metric $f$ (e.g., mean heat flux, breakthrough time, or centerline peak velocity):

1. Compute the **Grid Convergence Index (GCI)** (*Versteeg Eq. 10.9*):
   $$
   \mathrm{GCI}_{\text{fine}} = \frac{F_s\,|f_1 - f_2| / |f_1|}{r^p - 1}, \qquad F_s = 1.25
   $$
2. Once $\mathrm{GCI}_{\text{fine}}$ falls below your engineering tolerance (e.g. $1\%$), your solution is **grid-independent**.

## How CFVTool Automates Verification (`ctest`)

CFVTool ships with a two-layer automated verification suite (`Tests/` and `Examples/`):

1. **Unit & Gold-Matrix Tests (`Tests/`)**: Loads reference sparse matrices exported from MATLAB `FVTool` (`Tests/*.mtx`) and checks $\|\mathbf{M}_{\text{C++}} - \mathbf{M}_{\text{MATLAB}}\|_\infty < 10^{-12}$, plus tests for all 9 coordinate systems, field arithmetic, harmonic averaging, Rhie–Chow, and block solvers.
2. **Analytical & Benchmark Examples (`Examples/`)**: Almost every example checks its computed field against an analytical or published solution via `Examples/analytical.hpp` and returns a non-zero exit code if the error exceeds tolerance!

Run the entire verification suite with a single command:

```bash
ctest --test-dir build -C Release --output-on-failure
# Or run only the fast unit tests:
ctest --test-dir build -C Release -L unit
```
