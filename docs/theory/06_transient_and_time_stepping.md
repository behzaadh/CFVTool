# 6. Unsteady (Transient) Problems & Time Integration

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 8*. For more depth, see *Moukalled et al. (2016), Chapter 13*.
- Derive the $\theta$-family of time-stepping schemes: **Explicit Euler** ($\theta = 0$), **Crank–Nicolson** ($\theta = 1/2$), and **Fully Implicit Euler** ($\theta = 1$).
- Derive the **Fourier stability limit** $\mathrm{Fo} = \frac{\mathcal{D}\Delta t}{\Delta x^2} \le \frac{1}{2}$ for explicit diffusion and see what happens when it is violated.
- Use `transientTerm(phi, dt, alfa)` (implicit) and `solveExplicitPDE(...)` (explicit) in CFVTool.
- Benchmark transient heat conduction against exact analytical `erf` solutions (`Examples/heat_transfer_1d.cpp`).
:::

## Integrating in Both Space and Time

For a transient problem, we integrate the conservation law over both control volume $V_P$ **and** a discrete time step $\Delta t = t^{n+1} - t^n$:

$$
\alpha_P \frac{\phi_P^{n+1} - \phi_P^n}{\Delta t}
+ \theta\,\mathcal{L}(\boldsymbol{\phi}^{n+1})
+ (1 - \theta)\,\mathcal{L}(\boldsymbol{\phi}^{n})
= 0
$$

where $\mathcal{L}(\boldsymbol{\phi}) = \mathbf{M}_{\text{conv}}\boldsymbol{\phi} - \mathbf{M}_{\text{diff}}\boldsymbol{\phi} + \mathbf{M}_{\text{lin}}\boldsymbol{\phi} + \mathbf{b}_{\text{const}}$ is the spatial flux operator and $\theta \in [0, 1]$ controls the time weighting:

| Value of $\theta$ | Scheme Name | Time Accuracy | Stability Limit (1D Diffusion) | Linear Solve Needed? | CFVTool API |
|---|---|---|---|---|---|
| $\theta = 0$ | **Explicit (Forward) Euler** | $O(\Delta t)$ | $\mathrm{Fo} = \frac{\mathcal{D}\Delta t}{\Delta x^2} \le \frac{1}{2}$ | **No** (direct vector update) | `solveExplicitPDE` |
| $\theta = 1/2$ | **Crank–Nicolson** | $O(\Delta t^2)$ | Unconditionally stable *(wiggle-free if $\mathrm{Fo} \le 1$)* | Yes | Custom combination of $t^n$ and $t^{n+1}$ |
| $\theta = 1$ | **Fully Implicit (Backward) Euler** | $O(\Delta t)$ | **Unconditionally stable & bounded** (any $\Delta t > 0$) | Yes | `transientTerm` + `solvePDE` |

:::{figure} ../figures/fig_16_time_stepping_stencils.png
:name: fig-time-stencils
:width: 100%

**Space–time $(x, t)$ stencils for the three $\theta$-methods** (*cf. Versteeg & Malalasekera, Ch. 8*): Explicit Euler computes each $\phi_P^{n+1}$ directly from three known values at $t^n$; Crank–Nicolson averages old and new time levels; Fully Implicit Euler couples unknown neighbors at $t^{n+1}$ into a sparse linear system that stays unconditionally stable for any step size $\Delta t$.
:::

## Why Explicit Euler Is Unstable When $\mathrm{Fo} > 1/2$

Look at the 1D explicit diffusion update for a uniform grid:

$$
\phi_P^{n+1} = \underbrace{\left(1 - 2\,\mathrm{Fo}\right)}_{a_P^0}\phi_P^n + \mathrm{Fo}\,\phi_W^n + \mathrm{Fo}\,\phi_E^n,
\qquad \mathrm{Fo} = \frac{\mathcal{D}\Delta t}{\Delta x^2}
$$

By the **positive-coefficient rule** (*Versteeg Sec. 8.2.1*), all weights multiplying $\phi^n$ must be non-negative:

$$
1 - 2\,\mathrm{Fo} \ge 0 \;\;\Longleftrightarrow\;\; \Delta t \le \frac{\Delta x^2}{2\mathcal{D}}
$$

If you choose $\mathrm{Fo} > 0.5$, the coefficient $(1 - 2\,\mathrm{Fo})$ becomes **negative**: a hotter cell at step $n$ makes itself *colder* at step $n+1$. Errors grow exponentially with alternating signs until the solution is useless. Notice also that halving $\Delta x$ cuts the allowable explicit $\Delta t$ by a factor of **$4\times$** (and in 2D/3D, $\Delta t \le \frac{\Delta x^2}{2 d\,\mathcal{D}}$).

### Explicit Stepping in CFVTool (`solveExplicitPDE`)

For short-time studies or very small $\Delta t$ (like `Examples/diffusion_explicit.cpp`), CFVTool lets you step explicitly without assembling or factoring any matrix:

```cpp
// Examples/diffusion_explicit.cpp: dx = 0.05, D = 1.0 -> dt_max = 0.00125
const double dt = 0.001; // Fo = 0.4 <= 0.5 (safe)
for (int n = 0; n < 500; ++n)
{
    c = solveExplicitPDE(c, dt, divergenceTerm(Dface * gradientTerm(c)), BC);
}
```

### Fully Implicit Stepping in CFVTool (`transientTerm`)

For general engineering simulations, **Fully Implicit Euler** is the usual choice. Calling `transientTerm(phi_old, dt, alfa)` returns `(Mt, RHSt)` where:
- $M_{t, PP} = \alpha_P / \Delta t$ (added to every interior diagonal row, **increasing** diagonal dominance)
- $b_{t, P} = (\alpha_P / \Delta t)\,\phi_P^n$ (moves the old time level to the right-hand side)

```cpp
// Unconditionally stable implicit time loop with cached factorization
PDESolver solver;
const SpMat Mstatic = Mbc - diffusionTerm(Dface);
for (int n = 0; n < steps; ++n)
{
    const auto [Mt, RHSt] = transientTerm(T, dt, alpha);
    T = solver.solvePDE(mesh, Mt + Mstatic, RHSt + RHSbc);
}
```

:::{figure} ../figures/fig_17_explicit_stability_vs_implicit.png
:name: fig-transient-stability
:width: 100%

**Explicit and implicit time steps for 1D transient heat conduction, calculated with CFVTool** (*cf. Versteeg Ch. 8 & `Examples/heat_transfer_1d.cpp`*): (a) Explicit Euler (`solveExplicitPDE`) is accurate at $\mathrm{Fo} = 0.40$ but unstable at $\mathrm{Fo} = 0.62 > 0.5$; (b) Implicit Euler (`transientTerm`) matches the exact semi-infinite `erf` solution at $t = 0.005, 0.02, 0.06\text{ s}$.
:::

:::{dropdown} Student Self-Check: Grid Refinement Penalty for Explicit Schemes
A student runs `diffusion_explicit.cpp` on a 1D mesh of $N_x = 100$ cells ($\Delta x = 0.05\text{ m}, D = 1\text{ m}^2/\text{s}$) with $\Delta t = 0.001\text{ s}$ for $500$ steps to reach $t = 0.5\text{ s}$. They refine the mesh to $N_x = 400$ cells to improve spatial accuracy.
1. What is the new maximum stable explicit time step $\Delta t_{\max}$?
2. How many total time steps will the explicit solver now require to reach $t = 0.5\text{ s}$?

**Answer:**
1. $\Delta x$ drops by $4\times$ to $0.0125\text{ m}$, so $\Delta t_{\max} = \frac{(0.0125)^2}{2(1)} = 7.8125 \times 10^{-5}\text{ s}$ — **$16\times$ smaller**.
2. At least $0.5 / 7.8125\times 10^{-5} = 6400$ time steps instead of 500 ($12.8\times$ more), and each step does $4\times$ more work, so the run costs about $51\times$ more. If both runs used the largest stable time step, the factor would be $16 \times 4 = 64$. This is why implicit steps (`transientTerm` with a `PDESolver` that factorizes the matrix once) are usually better for diffusion on fine meshes.
:::
