CFVTool — Learn the Finite Volume Method
========================================

.. raw:: html

   <div class="cfv-hero">
     <div>
       <span class="cfv-badge">C++17 + Eigen</span>
       <span class="cfv-badge">Python · MATLAB · Julia</span>
       <span class="cfv-badge">1D · 2D · 3D &amp; Curvilinear</span>
       <span class="cfv-badge">Student FVM Course</span>
     </div>
     <h2>Learn Finite Volume Methods &amp; Build Real Transport Simulations</h2>
     <p>
       <strong>CFVTool</strong> is a structured-grid Finite Volume Method (FVM) library for
       convection–diffusion–reaction PDEs. This interactive textbook walks you from physical
       conservation laws and textbook derivations all the way to sparse matrix assembly,
       TVD flux limiters, SIMPLE pressure–velocity coupling, and high-performance C++ code.
     </p>
   </div>

.. figure:: images/example_results.png
   :alt: Four CFVTool simulation examples: acidizing wormholes, radial half-ring diffusion, heterogeneous reservoir waterflood, and lid-driven cavity
   :width: 100%

   **What you can simulate with CFVTool:** (top-left) reactive wormhole dissolution in carbonate rock,
   (top-right) transient diffusion on a polar half-ring, (bottom-left) two-phase waterflooding in a
   heterogeneous reservoir, and (bottom-right) incompressible Navier–Stokes flow in a lid-driven cavity.

Use It Right Away
-----------------

You don't need to compile anything or to know C++. In Python:

.. code-block:: bash

   python -m pip install cfvtool4py

:doc:`getting_started/ready_packages` has step-by-step instructions, from installing Python to your first picture,
and the compiled library for C++ programs.

Start Learning
--------------

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: 🚀 1. Getting Started
      :link: getting_started/ready_packages
      :link-type: doc

      Install the ready package or compile CFVTool, explore the Python/MATLAB/Julia bindings, and run your
      first moving-front convection–diffusion simulation.

   .. grid-item-card:: 📘 2. FVM Theory Textbook
      :link: theory/01_conservation_laws
      :link-type: doc

      Eight chapters with figures, based on *Versteeg & Malalasekera (2nd ed.)* and
      *Moukalled et al. (2016)*, covering conservation
      laws, structured grids, diffusion, boundary conditions, Peclet numbers, TVD limiters,
      time stepping, SIMPLE/Rhie–Chow, and grid convergence.

   .. grid-item-card:: 🧪 3. Worked Tutorials & Examples
      :link: tutorials/index
      :link-type: doc

      Hands-on walkthroughs of real programs in ``Examples/`` with analytical benchmarks
      (exact ``erf``, ``cosh``, exponential, periodic TVD, and Ghia et al. 1982).

   .. grid-item-card:: ⚙️ 4. Inside the C++ Engine & API
      :link: architecture/code_architecture
      :link-type: doc

      Understand how ``StaticGeometry``, ``stencilMatrix``, ghost cells, and ``PDESolver``
      work under the hood—plus the full cheat sheet and Doxygen C++ API reference.

The General Transport Equation
------------------------------

Every transport phenomenon—heat conduction, solute transport, groundwater flow, or momentum
conservation—shares one universal governing equation in CFVTool:

.. math::

   \underbrace{\alpha \frac{\partial \phi}{\partial t}}_{\text{Transient}}
   \;+\;
   \underbrace{\nabla \cdot (\mathbf{u}\,\phi)}_{\text{Convection}}
   \;+\;
   \underbrace{\nabla \cdot (-\mathcal{D}\nabla\phi)}_{\text{Diffusion}}
   \;+\;
   \underbrace{\beta \phi}_{\text{Linear source}}
   \;+\;
   \underbrace{\gamma}_{\text{Constant source}}
   \;=\; 0

Subject to the unified Robin boundary condition on every domain side:

.. math::

   A \frac{\partial \phi}{\partial n_{\text{axis}}} + B\,\phi = C

In CFVTool, you assemble this PDE term by term—just as you write it on paper:

.. list-table:: One-to-One Mapping Between PDE Terms and CFVTool Code
   :header-rows: 1
   :widths: 22 30 48

   * - Physical Term
     - Mathematical Form
     - CFVTool API Call
   * - Transient accumulation
     - :math:`\alpha \,\partial\phi / \partial t`
     - ``transientTerm(phi_old, dt, alfa)`` / ``solveExplicitPDE``
   * - Convection (advection)
     - :math:`\nabla \cdot (\mathbf{u}\phi)`
     - ``convectionTerm(u)``, ``convectionUpwindTerm(u)``, ``convectionTvdTerm(u, phi, "SUPERBEE")``
   * - Diffusion
     - :math:`\nabla \cdot (\mathcal{D}\nabla\phi)`
     - ``diffusionTerm(harmonicMean(D))`` *(enters with a minus sign)*
   * - Sources & sinks
     - :math:`\beta\phi + \gamma`
     - ``linearSourceTerm(beta)``, ``constantSourceTerm(gamma)``
   * - Boundary conditions
     - :math:`A\,\partial\phi/\partial x + B\phi = C`
     - ``createBC(mesh)`` + ``boundaryCondition(BC)``
   * - Linear solve
     - :math:`\mathbf{M}\boldsymbol{\phi} = \mathbf{b}`
     - ``solvePDE(mesh, M, b)``, ``PDESolver``, ``solveBlockPDE``

.. figure:: figures/fig_01_fvm_pipeline.png
   :alt: End-to-end Finite Volume Method pipeline mapped to CFVTool C++ functions
   :width: 100%

   **The CFVTool learning roadmap:** Every stage of a CFD solver—Pre-processing, Finite Volume
   Discretization, Sparse Linear Algebra, and Post-processing—maps directly to C++ calls.

.. toctree::
   :maxdepth: 2
   :caption: Getting Started
   :hidden:

   getting_started/ready_packages
   getting_started/installation
   getting_started/first_simulation

.. toctree::
   :maxdepth: 2
   :caption: Part I — FVM Theory (Textbook Guide)
   :hidden:

   theory/01_conservation_laws
   theory/02_meshes_and_coordinates
   theory/03_diffusion_and_averaging
   theory/04_boundary_conditions
   theory/05_convection_diffusion_and_tvd
   theory/06_transient_and_time_stepping
   theory/07_solvers_coupled_and_navier_stokes
   theory/08_verification_and_grid_convergence

.. toctree::
   :maxdepth: 2
   :caption: Part II — Inside CFVTool
   :hidden:

   architecture/code_architecture
   architecture/extending_cfvtool

.. toctree::
   :maxdepth: 2
   :caption: Part III — Worked Tutorials
   :hidden:

   tutorials/index
   tutorials/tutorial_1d_diffusion
   tutorials/tutorial_fin_and_radial
   tutorials/tutorial_convection_tvd
   tutorials/tutorial_lid_driven_cavity

.. toctree::
   :maxdepth: 2
   :caption: Reference
   :hidden:

   reference/api_cheatsheet
   reference/interfaces
   reference/bibliography
