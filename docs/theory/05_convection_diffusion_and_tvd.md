# 5. Convection–Diffusion, Peclet Number & TVD Schemes

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 5 & Appendix D*:
- Define convective flux $F$, diffusive conductance $D$, and the **cell Peclet number** $Pe = F / D$.
- Explain the three fundamental properties of FVM discretization schemes: **Conservativeness**, **Boundedness** (Scarborough criterion), and **Transportiveness**.
- Understand *why* Central Differencing (`convectionTerm`) oscillates for $|Pe| > 2$ and *why* First-Order Upwind (`convectionUpwindTerm`) introduces **numerical (false) diffusion**.
- Master **TVD schemes**, **Sweby's $r$–$\psi(r)$ diagram**, **deferred correction**, and every flux limiter built into CFVTool (`convectionTvdTerm`).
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

The dimensionless **cell Peclet number** $Pe$ measures the local ratio of convection to diffusion on one grid cell. It governs the entire behavior of convection discretization!

## The Three Fundamental Properties (Versteeg Sec. 5.4)

A trustworthy FVM scheme must respect three mathematical & physical principles:

1. **Conservativeness**: The flux leaving cell $P$ across face $e$ must use the *exact same formula* as the flux entering cell $E$ across face $w$, so interior fluxes telescope to zero (guaranteed automatically by CFVTool's face-based assembly).
2. **Boundedness (Scarborough Criterion)**: Without internal sources, $\phi$ must stay strictly between its boundary values (no unphysical overshoots or undershoots). A sufficient condition for the discrete equation $a_P \phi_P = \sum a_{nb} \phi_{nb}$ is that **all coefficients $a_{nb}$ and $a_P$ have the same sign** and $\sum |a_{nb}| / |a_P| \le 1$.
3. **Transportiveness**: As $Pe$ grows from $0$ to $\infty$, the physical influence of upstream vs. downstream neighbors becomes strongly asymmetric!

:::{figure} ../figures/fig_12_transportiveness_peclet.png
:name: fig-transportiveness
:width: 100%

**Physical transportiveness across Peclet regimes** (*inspired by Versteeg & Malalasekera, Fig. 5.9*): (left) At $Pe \approx 0$, diffusion spreads isotropically in circles so west and east neighbors matter equally; (middle) At $Pe = 1.5$, contours skew downstream; (right) At $Pe \gg 2$, information travels almost exclusively from upstream to downstream—symmetric interpolation violates physics!
:::

## Central Differencing vs. Upwind: Wiggles vs. Smearing

### Central Differencing (`convectionTerm`)
Linearly interpolating $\phi_e = \frac{1}{2}(\phi_P + \phi_E)$ yields second-order accuracy $O(\Delta x^2)$ with coefficients (for uniform $\Delta x, u > 0$):

$$
a_W = D + \frac{F}{2}, \qquad a_E = D - \frac{F}{2} = D\!\left(1 - \frac{Pe}{2}\right), \qquad a_P = a_W + a_E
$$

Look closely at $a_E = D(1 - Pe/2)$:
- Whenever **$Pe > 2$**, the coefficient **$a_E$ becomes NEGATIVE**, violating boundedness!
- The numerical solution develops violent **node-to-node oscillations ("wiggles")**, producing values above the maximum boundary value or below the minimum!

### First-Order Upwind (`convectionUpwindTerm`)
Upwind differencing respects transportiveness by taking the face value strictly from the **upstream** cell:

$$
\phi_e = \begin{cases} \phi_P & u_e \ge 0 \\ \phi_E & u_e < 0 \end{cases}
\;\;\Longrightarrow\;\;
a_W = D + \max(F, 0), \qquad a_E = D + \max(0, -F)
$$

Every coefficient is **always positive** for *any* $Pe$! Upwind is unconditionally bounded and wiggle-free—**but** it is only first-order accurate $O(\Delta x)$, introducing artificial **numerical (false) diffusion** of magnitude $\mathcal{D}_{\text{num}} \approx \frac{1}{2} |u| \Delta x$, which smears out sharp fronts!

:::{figure} ../figures/fig_13_peclet_wiggles_comparison.png
:name: fig-peclet-wiggles
:width: 100%

**Versteeg & Malalasekera Example 5.1 ($L = 1, \mathcal{D} = 0.1, \phi_0 = 1, \phi_L = 0$):** (a) At low $Pe = 0.2$, Central Differencing matches the exact exponential curve closely; (b) At $Pe = 5 > 2$ ($N = 5$), Central Differencing suffers severe unphysical overshoots ($\phi > 1$) while Upwind stays bounded; (c) Refining to $N = 20$ lowers $Pe$ to $1.25 < 2$, restoring Central Differencing's superior accuracy over diffusive Upwind.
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

**Yes—with Total Variation Diminishing (TVD) schemes** (*Versteeg & Malalasekera, Section 5.10 & Appendix D*)!

For flow $u_e > 0$, a TVD scheme writes the face value as the stable upwind value **plus a limited anti-diffusive correction**:

$$
\phi_e = \underbrace{\phi_P}_{\text{Upwind}} + \underbrace{\frac{1}{2}\,\psi(r_e)\,(\phi_E - \phi_P)}_{\text{Limited higher-order correction}}
$$

where the **consecutive gradient ratio** $r_e$ senses local smoothness (implemented in `src/internal/FaceReconstruction.hpp`):

$$
r_e = \frac{(\phi_P - \phi_W) / \delta x_w}{(\phi_E - \phi_P) / \delta x_e}
$$

- In a **smooth linear region**, $r \approx 1 \Rightarrow \psi(1) = 1$, recovering clean second-order accuracy!
- Near a **sharp extremum or shock**, $r \le 0 \Rightarrow \psi(r) = 0$, safely dropping back to monotone Upwind so **no new wiggles can ever form**!

### Sweby's TVD Diagram & CFVTool's Built-In Limiters

Sweby (1984) proved that a scheme is **second-order accurate and TVD** if and only if $\psi(r)$ passes through $(1, 1)$ and stays inside the shaded **Sweby second-order TVD region**. CFVTool implements **15 named flux limiters** in `CFVTool::fluxLimiter(name)` (case-insensitive):

| Limiter Name | Formula $\psi(r)$ (for $r > 0$, else $0$) | Character |
|---|---|---|
| `"MinMod"` | $\min(r, 1)$ | Most diffusive 2nd-order TVD bound (very safe) |
| `"VanLeer"` | $\dfrac{2r}{1 + r}$ | Smooth, symmetric, excellent all-rounder |
| `"MUSCL"` | $\min\!\left(2r, \frac{1+r}{2}, 2\right)$ | Van Leer's piecewise-linear MUSCL limiter |
| `"Koren"` | $\min\!\left(2r, \frac{1+2r}{3}, 2\right)$ | 3rd-order accurate in smooth regions |
| `"SUPERBEE"` | $\max\!\left(\min(2r, 1), \min(r, 2)\right)$ | Most compressive TVD bound (razor-sharp steps!) |
| `"VanAlbada1"`, `"VanAlbada2"`, `"QUICK"`, `"UMIST"`, `"CHARM"`, `"HCUS"`, `"HQUICK"`, `"Osher"`, `"Sweby"`, `"ospre"`, `"smart"` | See `src/fields/FieldVariables.cpp` | Specialized academic & industrial limiters |

:::{figure} ../figures/fig_14_sweby_tvd_diagram.png
:name: fig-sweby-tvd
:width: 96%

**Sweby's $r$–$\psi(r)$ TVD diagram** showing the 1st-order TVD envelope, the shaded 2nd-order Sweby region, unbounded Central Differencing ($\psi = 1$), and five key flux limiters built into CFVTool (`MinMod`, `VanLeer`, `MUSCL`, `Koren`, `SUPERBEE`).
:::

### Deferred Correction in CFVTool

Because $\psi(r)$ depends nonlinearly on $\phi$, putting it directly inside the sparse matrix would ruin diagonal dominance and widen the stencil. Instead, CFVTool uses **Hayase's Deferred Correction** (*Versteeg Sec. 5.10.2*):

$$
\underbrace{\mathbf{M}_{\text{upwind}}}_{\text{well-conditioned matrix}} \boldsymbol{\phi}^{(k+1)}
= \mathbf{b} + \underbrace{\mathbf{b}_{\text{TVD}}\!\left(\boldsymbol{\phi}^{(k)}\right)}_{\text{explicit anti-diffusive RHS}}
$$

`convectionTvdTerm(u, phi, "SUPERBEE")` returns the pair `(M_upwind, RHS_tvd)`. A few fixed-point iterations converge rapidly to the exact TVD solution:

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

**Periodic 1D pure advection of a square pulse + sine wave** (*cf. `Examples/convection_tvd.cpp`*): (a) First-order Upwind destroys the square pulse and damps the sine wave via numerical diffusion, whereas TVD VanLeer preserves both; (b) Comparing CFVTool limiters—`MinMod` slightly rounds corners, `VanLeer` balances both shapes smoothly, and `SUPERBEE` keeps the square step razor-sharp without any oscillation!
:::

:::{dropdown} Student Self-Check: Choosing a Convection Scheme
You are modeling a 1D tracer pulse ($D = 10^{-9}\text{ m}^2/\text{s}$, $u = 10^{-4}\text{ m/s}$, $\Delta x = 0.01\text{ m}$).
1. Compute the cell Peclet number $Pe$.
2. Which CFVTool convection function should you choose, and why?

**Answer:**
1. $Pe = \frac{10^{-4} \times 0.01}{10^{-9}} = 1000 \gg 2$ — strongly convection-dominated!
2. Never use `convectionTerm` here (it would produce huge wiggles). `convectionUpwindTerm` is bounded and fast for quick estimates, while `convectionTvdTerm(u, phi, "VanLeer")` or `"SUPERBEE"` with deferred correction captures the sharp tracer front cleanly without oscillations!
:::
