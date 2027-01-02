# Worked Tutorials & Examples Gallery

CFVTool ships with **30+ self-contained C++ examples** in the [`Examples/`](https://github.com/behzaadh/CFVTool/tree/main/Examples) folder. Almost every example automatically verifies its numerical solution against an analytical formula or published benchmark.

:::{figure} ../images/example_results.png
:width: 100%

**Highlights from `Examples/`:** Acidizing wormhole dissolution (`acidizing_core_flood`), 2D polar diffusion (`diffusion_radial_2d`), heterogeneous waterflooding (`two_phase_implicit`), and incompressible cavity flow (`lid_driven_cavity`).
:::

## Step-by-Step Guided Tutorials

Start here if you are learning FVM alongside CFVTool:

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} 1. Steady & Transient 1D Diffusion
:link: tutorial_1d_diffusion
:link-type: doc
**Beginner** — Walks through `diffusion_tutorial_1d.cpp`: linear steady state, implicit Euler time stepping, and analytical `erf` error checking.
:::

:::{grid-item-card} 2. Cooling Fin (Robin BCs) & Polar Half-Ring
:link: tutorial_fin_and_radial
:link-type: doc
**Intermediate** — Walks through `heat_conduction_fin.cpp` (2D convective Robin sign convention) and `diffusion_radial_2d.cpp` (non-Cartesian polar mesh).
:::

:::{grid-item-card} 3. Convection, Peclet Wiggles & TVD Limiters
:link: tutorial_convection_tvd
:link-type: doc
**Intermediate** — Walks through `convection_diffusion_1d.cpp` and `convection_tvd.cpp`: Central vs. Upwind vs. SUPERBEE deferred correction on a periodic ring.
:::

:::{grid-item-card} 4. Lid-Driven Cavity (SIMPLE + Rhie–Chow)
:link: tutorial_lid_driven_cavity
:link-type: doc
**Advanced** — Walks through `lid_driven_cavity.cpp`: incompressible Navier–Stokes solver, compared with the benchmark of Ghia, Ghia & Shin (1982).
:::

::::

## Complete Catalog of `Examples/`

Build all examples with `cmake --build build --config Release` and run them from `build/Examples/` (they write `.vtu` files into `output/`):

| Topic | Difficulty | Programs in `Examples/` |
|---|---|---|
| **First steps & diffusion** | Beginner | `diffusion_tutorial_1d`, `diffusion_tutorial_2d`, `diffusion_tutorial_3d`, `diffusion_dirichlet`, `diffusion_explicit`, `poisson_example`, `variables_in_space` |
| **Curvilinear meshes** | Beginner–Int. | `diffusion_radial_2d`, `diffusion_spherical_1d`, `diffusion_1d_spherical_transient` |
| **Convection & TVD** | Intermediate | `convection_diffusion_1d`, `convection_diffusion_2d`, `convection_diffusion_3d`, `convection_diffusion_transient_1d`, `convection_tvd`, `tracer_tvd`, `wave_equation_1d` |
| **Heat transfer & coupling** | Intermediate | `heat_transfer_1d`, `heat_conduction_fin`, `coupled_domains`, `phase_change_enthalpy` |
| **Navier–Stokes (SIMPLE)** | Advanced | `channel_flow`, `lid_driven_cavity` |
| **Two-phase porous media** | Advanced | `two_phase_implicit`, `two_phase_impes`, `fractured_reservoir`, `low_salinity_1d`, `capillary_pressure_fit` |
| **Reactive transport** | Advanced | `reaction_diffusion_1d`, `acidizing_core_flood` |
| **Solver benchmarking** | Intermediate | `solver_comparison` |
