# 1. Conservation Laws & The General Transport Equation

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapters 1–2*. For more depth, see *Moukalled et al. (2016), Chapters 3–5*.
- Derive the integral control-volume balance from the general scalar transport PDE using Gauss's divergence theorem.
- Recognize why the Finite Volume Method (FVM) guarantees **exact conservation** on any grid.
- Classify PDEs into **Elliptic**, **Parabolic**, and **Hyperbolic** types and understand what each means for boundary conditions and numerical schemes.
:::

## What Makes the Finite Volume Method Special?

Unlike the Finite Difference Method (which approximates derivatives pointwise via Taylor series), the **Finite Volume Method (FVM)** starts directly from the **physical conservation law** applied to a finite region of space called a **control volume (CV)**:

> **Rate of change of $\phi$ inside the CV**
> $+$ **Net rate of $\phi$ flowing OUT across the CV faces by convection**
> $=$ **Net rate of $\phi$ entering across the CV faces by diffusion**
> $+$ **Rate of creation of $\phi$ by internal sources**

Because the flux leaving cell $P$ through its east face $e$ is **identically equal** to the flux entering neighbor cell $E$ through its west face, FVM is **strictly conservative** by construction—even on coarse, stretched, or curved grids.

:::{figure} ../figures/fig_01_fvm_pipeline.png
:name: fig-fvm-pipeline
:width: 100%

**The three stages of a CFD simulation** (Versteeg & Malalasekera, Ch. 1) mapped directly onto CFVTool's C++ API: Pre-processing (mesh, fields, BCs), Solver (CV integration, sparse matrix assembly, linear solve), and Post-processing (ParaView VTK output and analytical verification).
:::

## The General Transport Equation

In *Versteeg & Malalasekera (Eq. 2.39)*, mass, momentum, energy, and chemical species all obey one general scalar transport equation for a conserved quantity $\phi$:

$$
\frac{\partial (\rho \phi)}{\partial t} + \operatorname{div}(\rho \phi \mathbf{u}) = \operatorname{div}(\Gamma \operatorname{grad}\phi) + S_\phi
$$

**CFVTool** writes this same law with all terms collected on the left-hand side and general coefficients $\alpha, \mathbf{u}, \mathcal{D}, \beta, \gamma$:

$$
\underbrace{\alpha \frac{\partial \phi}{\partial t}}_{\text{transient}}
+ \underbrace{\nabla \cdot (\mathbf{u}\,\phi)}_{\text{convection}}
+ \underbrace{\nabla \cdot (-\mathcal{D}\nabla\phi)}_{\text{diffusion}}
+ \underbrace{\beta \phi + \gamma}_{\text{linearized source}}
= 0
$$

| Physical Problem | $\phi$ | $\alpha$ | $\mathbf{u}$ | $\mathcal{D}$ | $-\beta\phi - \gamma$ |
|---|---|---|---|---|---|
| Heat conduction / convection | Temperature $T$ | $\rho c_p$ | $\rho c_p \mathbf{v}$ | Thermal conductivity $k$ | Volumetric heat generation $\dot{q}$ |
| Solute / tracer transport | Concentration $c$ | Porosity $\varphi$ | Darcy velocity $\mathbf{u}$ | $\varphi D_{\text{eff}}$ | Chemical reaction rate $R(c)$ |
| Single-phase Darcy flow | Pressure $p$ | Compressibility $\varphi c_t$ | $0$ | Mobility $k / \mu$ | Injection / production wells |
| Incompressible $x$-momentum | Velocity $u$ | Density $\rho$ | $\rho \mathbf{v}$ | Viscosity $\mu$ | Pressure gradient $-\partial p / \partial x$ |

## Control Volume Integration & Gauss's Divergence Theorem

The defining step of FVM is to integrate the governing PDE over each control volume $V_P$:

$$
\int_{V_P} \alpha \frac{\partial \phi}{\partial t}\,dV
+ \int_{V_P} \nabla \cdot (\mathbf{u}\,\phi)\,dV
- \int_{V_P} \nabla \cdot (\mathcal{D}\nabla\phi)\,dV
+ \int_{V_P} (\beta\phi + \gamma)\,dV
= 0
$$

Next, we invoke **Gauss's Divergence Theorem**, which converts volume integrals of divergences into **surface integrals of fluxes** across the control volume boundary $A$:

$$
\int_{V_P} (\nabla \cdot \mathbf{F})\,dV = \oint_{A} \mathbf{F} \cdot \mathbf{n}\,dA \approx \sum_{f \in \{w, e, s, n, b, t\}} \mathbf{F}_f \cdot \mathbf{A}_f
$$

where $\mathbf{A}_f = A_f \mathbf{n}_f$ is the outward-pointing face area vector. Defining the **total flux** $\mathbf{J} = \mathbf{u}\phi - \mathcal{D}\nabla\phi$, the semi-discrete conservation balance for cell $P$ becomes:

$$
\alpha_P V_P \frac{d\phi_P}{dt} + \sum_{f} \mathbf{J}_f \cdot \mathbf{A}_f + (\beta_P \phi_P + \gamma_P)\,V_P = 0
$$

Dividing through by cell volume $V_P$ produces the exact form implemented in `src/internal/GridGeometry.hpp`:

$$
\alpha_P \frac{d\phi_P}{dt} + \sum_{\text{axes}} \left( a_{\text{hi}} J_{\text{hi}} - a_{\text{lo}} J_{\text{lo}} \right) + \beta_P \phi_P + \gamma_P = 0,
\qquad a_f = \frac{A_f}{V_P}
$$

:::{figure} ../figures/fig_02_control_volume_balance.png
:name: fig-cv-balance
:width: 100%

**Finite-volume flux balance:** (left) 2D control volume $P$ exchanging total flux $\mathbf{J} = \mathbf{u}\phi - \mathcal{D}\nabla\phi$ with its four neighbors $W, E, S, N$ through faces $w, e, s, n$; (right) 3D hexahedral control volume showing outward face area vectors $\mathbf{A}_f$ and the discrete integral balance via Gauss's divergence theorem.
:::

## How CFVTool Mirrors This Algebra

Every term in the integral balance becomes an independent sparse matrix $\mathbf{M}_{\text{term}}$ (and/or right-hand side vector $\mathbf{b}_{\text{term}}$) acting on the global vector of cell unknowns $\boldsymbol{\phi}$:

$$
\underbrace{\left(\mathbf{M}_{\text{trans}} + \mathbf{M}_{\text{conv}} - \mathbf{M}_{\text{diff}} + \mathbf{M}_{\text{lin}} + \mathbf{M}_{\text{bc}}\right)}_{\mathbf{M}} \boldsymbol{\phi}
=
\underbrace{\mathbf{b}_{\text{trans}} - \mathbf{b}_{\text{const}} + \mathbf{b}_{\text{bc}}}_{\mathbf{b}}
$$

```cpp
// Every PDE term is built independently, then added:
const SpMat M = M_trans + M_conv - M_diff + M_lin + M_bc;
const VectorXd b = b_trans - b_const + b_bc;
const CellVariable phi = solvePDE(mesh, M, b);
```

## Classification of PDEs: Elliptic, Parabolic, and Hyperbolic

Physical behavior—and the boundary conditions you must supply—depends on the mathematical type of the PDE (*Versteeg & Malalasekera, Section 2.8*):

:::{figure} ../figures/fig_03_pde_classification.png
:name: fig-pde-class
:width: 100%

**Domains of dependence and zones of influence** for the three PDE classes: (left) **Elliptic** steady diffusion feels boundary conditions from every side simultaneously; (middle) **Parabolic** transient diffusion marches strictly forward in time; (right) **Hyperbolic** signals move with finite speed. The wave equation has two characteristics, $x \pm ct = \text{const}$, so its zones are cones. Pure advection has only one, $x - ut = \text{const}$.
:::

| PDE Class | Prototype Equation | Physical Example | Required Data | CFVTool Examples |
|---|---|---|---|---|
| **Elliptic** | $-\nabla\cdot(\mathcal{D}\nabla\phi) = S$ | Steady heat conduction, Darcy pressure | Boundary conditions on **all** sides | `diffusion_tutorial_1d`, `heat_conduction_fin`, `poisson_example` |
| **Parabolic** | $\frac{\partial\phi}{\partial t} - \nabla\cdot(\mathcal{D}\nabla\phi) = 0$ | Unsteady heat transfer, transient diffusion | **Initial condition** + BCs on all sides | `heat_transfer_1d`, `diffusion_explicit`, `diffusion_radial_2d` |
| **Hyperbolic** | $\frac{\partial\phi}{\partial t} + \nabla\cdot(\mathbf{u}\phi) = 0$ | Pure tracer advection, shock waves | **Initial condition** + **inflow** BC (or periodic) | `convection_tvd`, `tracer_tvd`, `wave_equation_1d` |

:::{dropdown} Student Self-Check: Flux Balance & PDE Classification
1. Why does CFVTool divide the discrete conservation equation by cell volume $V_P$ (storing $a_f = A_f / V_P$)?
2. If you solve steady pure diffusion ($\alpha = 0, \mathbf{u} = 0$) with **only zero-gradient Neumann BCs** on every wall, what happens physically and algebraically?

**Answers:**
1. Dividing by $V_P$ makes the transient term simply $\alpha_P (\phi_P^{n+1}-\phi_P^n)/\Delta t$ and source terms simply $\beta_P\phi_P + \gamma_P$, keeping all equations well-scaled across Cartesian, cylindrical, and spherical meshes (Total integral conservation is still exact because `domainInt(phi)` multiplies each cell by its matching `cellVolume(mesh)`.)
2. Physically, any constant shift $\phi + C$ satisfies the equation and all BCs, so the steady temperature is non-unique. Algebraically, the matrix $\mathbf{M}$ is **singular** (zero eigenvalue). You must fix the level with at least one Dirichlet or Robin value, as `lid_driven_cavity.cpp` does for the pressure at one bottom face. Besides this, a steady solution exists only if the sources and the boundary fluxes add up to zero; otherwise $\phi$ would rise or fall forever.
:::
