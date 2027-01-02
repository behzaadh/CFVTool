# 5. Convection–Diffusion, Peclet Number & TVD Schemes

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 5 & Appendix D*. For more depth, see *Moukalled et al. (2016), Chapter 11* (convection) *and Chapter 12* (high-resolution schemes).
- Define convective flux $F$, diffusive conductance $D$, and the **cell Peclet number** $Pe = F / D$.
- Explain the three fundamental properties of FVM discretization schemes: **Conservativeness**, **Boundedness** (Scarborough criterion), and **Transportiveness**.
- Understand *why* Central Differencing (`convectionTerm`) oscillates for $|Pe| > 2$ and *why* First-Order Upwind (`convectionUpwindTerm`) introduces **numerical (false) diffusion**.
- Use **TVD schemes**, **Sweby's $r$–$\psi(r)$ diagram**, **deferred correction**, and every flux limiter built into CFVTool (`convectionTvdTerm`).
:::

## The 1D Steady Convection–Diffusion Equation

When a fluid moves at velocity $u$ while a scalar $\phi$ also diffuses with diffusivity $\mathcal{D}$, steady conservation reads:

$$
\frac{d}{dx}(u\phi) = \frac{d}{dx}\!\left(\mathcal{D}\frac{d\phi}{dx}\right)
$$

Integrating over control volume $P$ between faces $w$ and $e$:

$$
F_e \phi_e - F_w \phi_w = D_e (\phi_E - \phi_P) - D_w (\phi_P - \phi_W)
$$

where the **convective flux strength** $F$ and **diffusive conductance** $D$ are:

$$
F = u, \qquad D = \frac{\mathcal{D}}{\delta x}, \qquad
\mathbf{Pe} = \frac{F}{D} = \frac{u\,\delta x}{\mathcal{D}}
$$

The dimensionless **cell Peclet number** $Pe$ measures the local ratio of convection to diffusion on one grid cell. It decides which convection schemes work well.

## The Three Fundamental Properties (Versteeg Sec. 5.4)

A trustworthy FVM scheme must respect three mathematical & physical principles:

1. **Conservativeness**: The flux leaving cell $P$ across face $e$ must use the *exact same formula* as the flux entering cell $E$ across face $w$, so interior fluxes telescope to zero (guaranteed automatically by CFVTool's face-based assembly).
2. **Boundedness (Scarborough Criterion)**: Without internal sources, $\phi$ must stay strictly between its boundary values (no unphysical overshoots or undershoots). For the discrete equation $a_P \phi_P = \sum a_{nb} \phi_{nb}$, it is sufficient that **all coefficients $a_{nb}$ and $a_P$ have the same sign** and that $\sum |a_{nb}| / |a_P| \le 1$ at all nodes and $< 1$ at one node at least (*Eq. 5.22*). The node with $< 1$ is usually next to a Dirichlet boundary; without it, the system can be singular. Here $a_P$ is positive, unlike the diagonal of `diffusionTerm` in [Chapter 3](03_diffusion_and_averaging.md).
3. **Transportiveness**: As $Pe$ grows from $0$ to $\infty$, the physical influence of upstream vs. downstream neighbors becomes strongly asymmetric.

:::{figure} ../figures/fig_12_transportiveness_peclet.png
:name: fig-transportiveness
:width: 100%

**Physical transportiveness across Peclet regimes** (*inspired by Versteeg & Malalasekera, Fig. 5.9*): (left) At $Pe \approx 0$, diffusion spreads isotropically in circles so west and east neighbors matter equally; (middle) At $Pe = 1.5$, contours skew downstream; (right) At $Pe \gg 2$, information travels almost exclusively from upstream to downstream, which symmetric interpolation does not represent.
:::

## Central Differencing vs. Upwind: Wiggles vs. Smearing

### Central Differencing (`convectionTerm`)
Linearly interpolating $\phi_e = \frac{1}{2}(\phi_P + \phi_E)$ yields second-order accuracy $O(\Delta x^2)$ with coefficients (for uniform $\Delta x, u > 0$):

$$
a_W = D + \frac{F}{2}, \qquad a_E = D - \frac{F}{2} = D\!\left(1 - \frac{Pe}{2}\right), \qquad a_P = a_W + a_E
$$

Look closely at $a_E = D(1 - Pe/2)$:
- Whenever **$Pe > 2$**, the coefficient **$a_E$ becomes negative**, and boundedness is no longer guaranteed.
- The numerical solution can develop **node-to-node oscillations ("wiggles")** with values above the largest or below the smallest boundary value.

### First-Order Upwind (`convectionUpwindTerm`)
Upwind differencing respects transportiveness by taking the face value strictly from the **upstream** cell:

$$
\phi_e = \begin{cases} \phi_P & u_e \ge 0 \\ \phi_E & u_e < 0 \end{cases}
\;\;\Longrightarrow\;\;
a_W = D + \max(F, 0), \qquad a_E = D + \max(0, -F)
$$

Every coefficient is **always positive** for *any* $Pe$. Upwind is unconditionally bounded and wiggle-free—**but** it is only first-order accurate $O(\Delta x)$, introducing artificial **numerical (false) diffusion** of magnitude $\mathcal{D}_{\text{num}} \approx \frac{1}{2} |u| \Delta x$, which smears out sharp fronts.

:::{figure} ../figures/fig_13_peclet_wiggles_comparison.png
:name: fig-peclet-wiggles
:width: 100%

**CFVTool results for Versteeg & Malalasekera, Example 5.1 ($L = 1, \mathcal{D} = 0.1, \phi_0 = 1, \phi_L = 0$):** (a) At low $Pe = 0.2$, Central Differencing matches the exact exponential curve closely; (b) At $Pe = 5 > 2$ ($N = 5$), Central Differencing has large unphysical overshoots ($\phi > 1$) while Upwind stays bounded; (c) Refining to $N = 20$ lowers $Pe$ to $1.25 < 2$, restoring Central Differencing's superior accuracy over diffusive Upwind.
:::

Compare this directly with `Examples/convection_diffusion_1d.cpp`:

```cpp
const auto uFace = createFaceVariable(m.MS, u);
const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, D)));
const auto [Mbc, RHSbc] = boundaryCondition(BC);

// Compare central differencing vs. first-order upwind in 2 lines:
const auto central = solvePDE(m.MS, convectionTerm(uFace)       - Mdiff + Mbc, RHSbc);
const auto upwind  = solvePDE(m.MS, convectionUpwindTerm(uFace) - Mdiff + Mbc, RHSbc);
```

## TVD Schemes & Flux Limiters (`convectionTvdTerm`)

Can we get **both** high accuracy (sharp fronts like Central/QUICK) **and** strict monotonicity (zero wiggles like Upwind)?

**Yes—with Total Variation Diminishing (TVD) schemes** (*Versteeg & Malalasekera, Section 5.10 & Appendix D*).

For flow $u_e > 0$, a TVD scheme writes the face value as the stable upwind value **plus a limited anti-diffusive correction**:

$$
\phi_e = \underbrace{\phi_P}_{\text{Upwind}} + \underbrace{\frac{1}{2}\,\psi(r_e)\,(\phi_E - \phi_P)}_{\text{Limited higher-order correction}}
$$

where the **consecutive gradient ratio** $r_e$ senses local smoothness (implemented in `src/internal/FaceReconstruction.hpp`):

$$
r_e = \frac{(\phi_P - \phi_W) / \delta x_w}{(\phi_E - \phi_P) / \delta x_e}
$$

- In a **smooth linear region**, $r \approx 1 \Rightarrow \psi(1) = 1$, which gives second-order accuracy.
- Near a **sharp extremum or shock**, $r \le 0 \Rightarrow \psi(r) = 0$: the scheme falls back to upwind, so **no new wiggles form**.

### Sweby's TVD Diagram & CFVTool's Built-In Limiters

Sweby (1984) showed that a scheme is **TVD** if $0 \le \psi(r) \le \min(2r, 2)$, and that the limiter of a **second-order** scheme passes through $(1, 1)$. Most limiters stay inside the darker **second-order TVD region** of the figure below. CFVTool has **16 limiters**, which `CFVTool::fluxLimiter(name)` finds by name (upper or lower case):

| Limiter Name | Formula $\psi(r)$ for $r > 0$ | Character |
|---|---|---|
| `"MinMod"` | $\min(r, 1)$ | Most diffusive 2nd-order TVD bound (very safe) |
| `"VanLeer"` | $\dfrac{2r}{1 + r}$ | Smooth, symmetric, excellent all-rounder |
| `"MUSCL"` | $\min\!\left(2r, \frac{1+r}{2}, 2\right)$ | Van Leer's piecewise-linear MUSCL limiter |
| `"Koren"` | $\min\!\left(2r, \frac{2+r}{3}, 2\right)$ | 3rd-order accurate in smooth regions |
| `"SUPERBEE"` | $\max\!\left(\min(2r, 1), \min(r, 2)\right)$ | Upper bound of the region: keeps steps sharp, but steepens smooth profiles |
| `"QUICK"` | $\min\!\left(2r, \frac{3+r}{4}, 2\right)$ | Limited QUICK scheme |
| `"UMIST"` | $\min\!\left(2r, \frac{1+3r}{4}, \frac{3+r}{4}, 2\right)$ | Symmetric version of QUICK |
| `"Osher"` | $\min\!\left(r, \frac{3}{2}\right)$ | Like MinMod for $r < 1$ |
| `"Sweby"` | $\max\!\left(\min(\frac{3}{2}r, 1), \min(r, \frac{3}{2})\right)$ | Between MinMod and SUPERBEE |
| `"VanAlbada1"` | $\dfrac{r + r^2}{1 + r^2}$ | Smooth; negative for $-1 < r < 0$ |
| `"VanAlbada2"` | $\dfrac{2r}{1 + r^2}$ | Smooth; goes to 0 for large $r$; negative for $r < 0$ |
| `"ospre"` | $\dfrac{3}{2}\,\dfrac{r^2 + r}{r^2 + r + 1}$ | Smooth; negative for $-1 < r < 0$ |
| `"CHARM"` | $\dfrac{r(r + 3)}{(r + 1)^2}$ | Smooth; $\psi > 2r$ for small $r$ |
| `"HCUS"` | $\dfrac{3r}{2r + 1}$ | Smooth, 3rd-order accurate in smooth regions; $\psi > 2r$ for small $r$ |
| `"HQUICK"` | $\dfrac{4r}{3r + 1}$ | Smooth QUICK; $\psi > 2r$ for small $r$ |
| `"smart"` | $\min\!\left(4r, \frac{3+r}{4}, 2\right)$ | QUICK with a wider bound; $\psi > 2r$ for small $r$ |

For $r \le 0$, all limiters are $0$ except the three marked as negative.

:::{note}
**Which $r$?** Papers and websites define $r$ in two ways: as here (upstream difference / downstream difference), or as its inverse. A formula for one definition must be converted with $\psi(r) \to r\,\psi(1/r)$ before it is used with the other. Symmetric limiters such as `MinMod` and `VanLeer` do not change, but `Koren`, `CHARM`, `HCUS`, `HQUICK` and `smart` do. Without the conversion, `Koren` is only second-order accurate, and the other four can exceed $2$, so that the face value overshoots the downstream cell. CFVTool uses the converted formulas; MATLAB FVTool uses the unconverted ones.

`CHARM`, `HCUS`, `HQUICK` and `smart` leave the TVD region for small $r$. Face values still stay between the two cell values (the convection boundedness criterion, *Moukalled et al., Section 12.2*), but with explicit time steps they need a smaller Courant number: at most $1/3$ for `HQUICK` and `smart` instead of $1/2$.
:::

:::{figure} ../figures/fig_14_sweby_tvd_diagram.png
:name: fig-sweby-tvd
:width: 96%

**Sweby's $r$–$\psi(r)$ TVD diagram** showing the 1st-order TVD envelope, the shaded 2nd-order Sweby region, Central Differencing ($\psi = 1$, not TVD for $r < 0.5$), and five limiters of CFVTool, with values from `tvdMean` (`MinMod`, `VanLeer`, `MUSCL`, `Koren`, `SUPERBEE`).
:::

### Deferred Correction in CFVTool

Because $\psi(r)$ depends nonlinearly on $\phi$, putting it directly inside the sparse matrix would weaken the diagonal dominance and widen the stencil. Instead, CFVTool uses **deferred correction** (*Versteeg & Malalasekera, Sections 5.9.3 and 5.10.5; Moukalled et al., Sections 11.8 and 12.7*):

$$
\underbrace{\mathbf{M}_{\text{upwind}}}_{\text{well-conditioned matrix}} \boldsymbol{\phi}^{(k+1)}
= \mathbf{b} + \underbrace{\mathbf{b}_{\text{TVD}}\!\left(\boldsymbol{\phi}^{(k)}\right)}_{\text{explicit anti-diffusive RHS}}
$$

`convectionTvdTerm(u, phi, "SUPERBEE")` returns the pair `(M_upwind, RHS_tvd)`. A few iterations are usually enough to converge to the TVD solution:

```cpp
// From Examples/convection_tvd.cpp: deferred correction inside each time step
for (int k = 0; k < 5; ++k)
{
    const auto [Mconv, RHSconv] = convectionTvdTerm(uFace, tvd, "SUPERBEE");
    tvd = solvePDE(m.MS, Mt + Mconv + Mbc, RHSt + RHSbc + RHSconv);
}
```

:::{figure} ../figures/fig_15_tvd_advection_test.png
:name: fig-tvd-advection
:width: 100%

**A square pulse and a sine wave after one round through a periodic domain**, calculated with CFVTool on 200 cells (*cf. `Examples/convection_tvd.cpp`*): (a) numerical diffusion of first-order upwind smears the pulse and almost removes the sine wave, whereas `VanLeer` keeps both; (b) `MinMod` lowers the sine peaks most, `VanLeer` less, and `SUPERBEE` keeps the step sharp but flattens the sine peaks. No limiter oscillates. The time steps are explicit and second-order accurate (two-stage Runge–Kutta with `tvdMean` and `solveExplicitPDE`), so the differences come from the space discretization.
:::

:::{dropdown} Student Self-Check: Choosing a Convection Scheme
You are modeling a 1D tracer pulse ($D = 10^{-9}\text{ m}^2/\text{s}$, $u = 10^{-4}\text{ m/s}$, $\Delta x = 0.01\text{ m}$).
1. Compute the cell Peclet number $Pe$.
2. Which CFVTool convection function should you choose, and why?

**Answer:**
1. $Pe = \frac{10^{-4} \times 0.01}{10^{-9}} = 1000 \gg 2$ — strongly convection-dominated.
2. Do not use `convectionTerm` here: it would produce large wiggles. `convectionUpwindTerm` is bounded and fast for quick estimates, while `convectionTvdTerm(u, phi, "VanLeer")` or `"SUPERBEE"` with deferred correction keeps the front sharp without oscillations.
:::
