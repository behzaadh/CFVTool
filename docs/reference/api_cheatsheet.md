# CFVTool API Cheat Sheet & Doxygen Reference

:::{admonition} Full C++ Doxygen Reference
:class: note
Looking for every struct member, overload, and header comment generated directly from `src/`?
Open the <a href="../api/index.html"><strong>Full C++ Doxygen API Reference</strong></a> *(built automatically alongside this site on GitHub Pages, or locally via `cmake --build build --target doc`)*.
:::

## 1. Mesh Generation (`src/cfvtool.h`)

| Function | Geometry Tag | Arguments |
|---|---|---|
| `createMesh1D(Nx, Lx)` / `(xFaces)` | `eCartesian_1D` | Uniform or non-uniform 1D $x$ |
| `createMesh2D(Nx, Ny, Lx, Ly)` / `(xFaces, yFaces)` | `eCartesian_2D` | Uniform or non-uniform 2D $(x, y)$ |
| `createMesh3D(Nx, Ny, Nz, Lx, Ly, Lz)` / `(x, y, z)` | `eCartesian_3D` | Uniform or non-uniform 3D $(x, y, z)$ |
| `createMeshCylindrical1D(Nr, Lr)` / `(rFaces)` | `eCylindrical_1D` | Axisymmetric radial $r$ |
| `createMeshSpherical1D(Nr, Lr)` / `(rFaces)` | `eSpherical_1D` | Spherical radial $r$ (exact shell volume) |
| `createMeshCylindrical2D(Nr, Nz, Lr, Lz)` / `(r, z)` | `eCylindrical_2D` | Axisymmetric $(r, z)$ |
| `createMeshRadial2D(Nr, Nth, Lr, Lth)` / `(r, th)` | `eRadial_2D` | Polar $(r, \theta)$ |
| `createMeshCylindrical3D(Nr, Nth, Nz, ...)` | `eCylindrical_3D` | 3D cylinder $(r, \theta, z)$ |
| `createMeshSpherical3D(Nr, Nth, Nphi, ...)` | `eSpherical_3D` | 3D sphere $(r, \theta, \phi)$ |

All `createMesh*` wrappers expose the mesh struct as `.MS` (type `MeshStructure`).

## 2. Field Variables & Face Averages (`src/fields/`)

| Function | Purpose |
|---|---|
| `createCellVariable(mesh, val, &BC)` | Cell-centered scalar $\phi_P$ with ghost padding (`BC` optional) |
| `createFaceVariable(mesh, val)` | Staggered face scalar/vector (`Xvalue`, `Yvalue`, `Zvalue`) |
| `createCellVector(mesh, x, y, z)` | Cell-centered 3-component vector |
| `interiorValues(phi)` | Strips ghost layers, returning interior matrix |
| `cellVolume(mesh)` / `domainInt(phi)` | Cell volumes and the integral $\int_\Omega \phi\,dV$ (exact volumes, except `eSpherical_3D`: midpoint formula) |
| `harmonicMean(D)` | Flux-continuous face average, for diffusivity and permeability |
| `arithmeticMean(phi)` / `geometricMean(phi)` / `linearMean(phi)` | Weighted arithmetic, geometric, and linear face averages |
| `upwindMean(phi, u)` / `tvdMean(phi, u, limiter)` | Velocity-biased upwind and TVD face reconstructions |
| `celleval(f, a, ...)` / `funceval(f, a, ...)` | Apply scalar C++ function cell-by-cell or face-by-face |

## 3. Boundary Conditions (`src/cfvtool.h`, `src/boundary/`)

| Function / Field | Purpose |
|---|---|
| `createBC(mesh)` | Allocates `Left`, `Right`, `Bottom`, `Top`, `Back`, `Front` with zero-gradient default ($A=1, B=0, C=0$) |
| `BC.<Side>.A / B / C` | Coefficients for $A\,\partial\phi/\partial x_i + B\,\phi = C$ |
| `BC.<Side>.Periodic = true` | Enables periodic wrap-around on opposite sides |
| `boundaryCondition(BC)` | Returns `std::tuple<SpMat, VectorXd>` `(Mbc, bbc)` |
| `cellBoundary(interior, BC)` | Explicitly pads interior values with BC-consistent ghost cells |

## 4. Discretization Operators (`src/discretization/`)

| Function | Math Discretized | Return Type |
|---|---|---|
| `diffusionTerm(Dface)` | $+\nabla\cdot(\mathcal{D}\nabla\phi)$ *(subtract in PDE)* | `SpMat` |
| `convectionTerm(uface)` | $+\nabla\cdot(\mathbf{u}\phi)$ (2nd-order central) | `SpMat` |
| `convectionUpwindTerm(uface)` | $+\nabla\cdot(\mathbf{u}\phi)$ (1st-order upwind) | `SpMat` |
| `convectionTvdTerm(uface, phi, limiter)` | Upwind matrix + explicit TVD deferred-correction RHS | `(SpMat, VectorXd)` |
| `convectionTvdRHS(uface, phi, limiter)` | Explicit TVD correction RHS only | `VectorXd` |
| `transientTerm(phi_old, dt, alfa)` | $+\alpha(\phi^{n+1}-\phi^n)/\Delta t$ (implicit Euler) | `(SpMat, VectorXd)` |
| `linearSourceTerm(mesh, beta)` / `(k_field)` | $+\beta\phi$ diagonal matrix | `SpMat` |
| `constantSourceTerm(mesh, gamma)` / `(phi)` | $+\gamma$ explicit RHS vector | `VectorXd` |
| `gradientTerm(phi)` / `gradientCellTerm(phi)` | Face gradient (`FaceVariable`) / cell gradient (`CellVector`) | `FaceVariable` / `CellVector` |
| `divergenceTerm(F)` | Explicit divergence $\nabla\cdot\mathbf{F}$ | `VectorXd` |
| `RhieChow(U, V, U_aP, V_aP, P, dPdx, dPdy)` | Checkerboard-free collocated face velocity (2D Cartesian) | `FaceVariable` |

**Flux limiters (`fluxLimiter(name)`):** `"SUPERBEE"`, `"MinMod"`, `"VanLeer"`, `"VanAlbada1"`, `"VanAlbada2"`, `"MUSCL"`, `"Koren"`, `"QUICK"`, `"UMIST"`, `"CHARM"`, `"HCUS"`, `"HQUICK"`, `"Osher"`, `"Sweby"`, `"ospre"`, `"smart"`. The formulas are in [Chapter 5](../theory/05_convection_diffusion_and_tvd.md).

## 5. Solvers, Block Systems & Output (`src/solvers/`, `src/visualization/`)

| Function / Class | Purpose |
|---|---|
| `solvePDE(mesh, M, b, options)` | Solves $\mathbf{M}\boldsymbol{\phi}=\mathbf{b}$ with equilibration scaling and wraps in `CellVariable` |
| `PDESolver(options)` | Reusable solver caching LU factorization / PARDISO symbolic analysis across time steps |
| `solveExplicitPDE(phi_old, dt, rhs, BC [, alfa])` | Forward Euler explicit step + ghost refresh |
| `blockMatrix({{M11, M12}, ...})` / `blockVector(...)` | Assembles coupled multi-PDE sparse systems |
| `solveBlockPDE(mesh, M, b, options)` | Solves coupled block system, returning `std::vector<CellVariable>` |
| `setSolverThreads(n)` / `hasMKL()` / `hasOpenMP()` | Number of threads; is oneMKL installed, and is the library built with OpenMP? |
| `setMKLFolder(folder)` | Folder of oneMKL, if it is in an unusual place |
| `exportVtu(mesh, phi, path [, VtuFormat::Binary])` | Single-field VTK XML export for ParaView |
| `VtuWriter` | Multi-field VTK XML writer (`writeGrid`, `writeCellScalar`, `close`) |
