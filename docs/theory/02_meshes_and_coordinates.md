# 2. Structured Meshes, Ghost Cells & Curvilinear Coordinates

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 4, Chapter 11 & Appendix B*. For more depth, see *Moukalled et al. (2016), Chapter 6* (meshes) *and Section 8.5* (non-Cartesian orthogonal grids).
- Understand the cell-centered FVM grid layout: cell centers $P$, faces $w, e, s, n$, and uniform vs. non-uniform widths.
- Learn how CFVTool uses **ghost cells** to keep boundary stencils identical to interior stencils.
- Use CFVTool's column-major 2D/3D linear indexing $G(i,j)$ and staggered `CellVariable` vs. `FaceVariable` arrays.
- See how `internal::StaticGeometry` handles **9 coordinate systems** (Cartesian, Cylindrical, Polar/Radial, Spherical) without run-time tests of the geometry inside the loops.
:::

## Cell-Centered Grids & Ghost Cells

To discretize a 1D domain $[0, L_x]$ into $N_x$ control volumes, CFVTool places:
- **$N_x + 1$ cell faces** at `Facecenters.X`: $x_{f,0} = 0, \dots, x_{f,N_x} = L_x$.
- **$N_x$ interior cell centers** at `Cellcenters.X`: $x_{P,i} = \frac{1}{2}(x_{f,i} + x_{f,i+1})$ for $i = 0, \dots, N_x - 1$.
- **2 ghost cells** (one outside the left wall at padded index `0`, and one outside the right wall at padded index `Nx + 1`) whose cell widths mirror the adjacent boundary cell.

:::{figure} ../figures/fig_04_1d_grid_ghost_cells.png
:name: fig-1d-grid
:width: 100%

**1D structured meshes in CFVTool:** (top) Uniform mesh created by `createMesh1D(Nx, Lx)` showing interior cells `1..Nx`, ghost cells `0` and `Nx+1`, face indices `0..Nx`, and cell-to-cell distance $\delta x_{PE} = \frac{1}{2}(\Delta x_P + \Delta x_E)$; (bottom) Non-uniform mesh created by `createMesh1D(xFaceCenters)`, where faces sit at the physical boundaries of each control volume (*Practice B* in Versteeg & Malalasekera, Appendix B).
:::

Why does CFVTool follow **Practice B** (defining faces first, then placing nodes at cell centroids)?
1. Material interfaces (e.g., rock strata or composite walls) align **exactly** with control-volume faces.
2. Domain boundaries coincide **exactly** with faces `0` and `Nx`, making flux balances exact.
3. Non-uniform grid stretching near boundary layers is simple: pass a non-uniform `VectorXd` of face locations to `createMesh1D`, `createMesh2D`, or `createMesh3D`.

```cpp
// Uniform 1D mesh: 20 cells on [0, 50]
auto m_uni = createMesh1D(20, 50.0);

// Non-uniform 1D mesh: clustered near x = 0
VectorXd xFaces(6);
xFaces << 0.0, 0.05, 0.15, 0.35, 0.65, 1.0;
auto m_stretch = createMesh1D(xFaces);
```

## 2D/3D Padded Indexing & Staggered Face Variables

Every PDE operator produces a square sparse matrix $\mathbf{M}$ of size $N_{\text{tot}} \times N_{\text{tot}}$, where:
- **1D:** $N_{\text{tot}} = N_x + 2$
- **2D:** $N_{\text{tot}} = (N_x + 2)(N_y + 2)$
- **3D:** $N_{\text{tot}} = (N_x + 2)(N_y + 2)(N_z + 2)$

To map 2D padded coordinates $(i, j)$ to a row/column of $\mathbf{M}$, CFVTool uses column-major indexing (`src/internal/GridIndex.hpp`), matching Eigen's default storage and MATLAB's `FVTool` stencil order:

$$
G(i, j) = i + j\,(N_x + 2), \qquad G(i, j, k) = i + j\,(N_x + 2) + k\,(N_x + 2)(N_y + 2)
$$

Meanwhile, **flux quantities** (diffusivity $\mathcal{D}$ and velocity $\mathbf{u}$) live on the **staggered cell faces** inside `FaceVariable`:
- `Xvalue`: $(N_x + 1) \times N_y$ in 2D (vertical faces carrying $x$-fluxes)
- `Yvalue`: $N_x \times (N_y + 1)$ in 2D (horizontal faces carrying $y$-fluxes)
- `Zvalue`: $N_x \times N_y(N_z + 1)$ in 3D (front/back faces carrying $z$-fluxes)

:::{figure} ../figures/fig_05_2d_indexing_staggered.png
:name: fig-2d-indexing
:width: 100%

**2D storage layout in CFVTool:** (left) Padded cell array showing interior cells (blue), boundary ghost cells (amber), unused corner ghosts (gray), and linear index $G(i,j) = i + j(N_x+2)$; (right) Staggered layout comparing cell-centered `CellVariable` nodes against `FaceVariable::Xvalue` (east/west faces) and `FaceVariable::Yvalue` (north/south faces).
:::

:::{note}
**Corner Ghost Cells:** In 2D and 3D, corner ghost cells (like `(0, 0)` or `(Nx+1, Ny+1)`) are never read by any 5-point or 7-point discretization stencil. `boundaryCondition2D` assigns them a well-scaled diagonal entry so the linear system stays non-singular, and `interiorValues(phi)` strips all ghost layers automatically before you compute norms or plot results.
:::

## Curvilinear Coordinate Systems (`StaticGeometry`)

Many transport phenomena happen in pipes, heat exchangers, spheres, or radial well patterns. Rather than approximating a circle with a staircase Cartesian mesh, CFVTool supports **9 orthogonal coordinate systems** directly:

| Factory Function | Geometry Tag (`Dimension`) | Coordinates | Typical Application |
|---|---|---|---|
| `createMesh1D` | `eCartesian_1D` (1.0) | $x$ | Rods, slabs, 1D channels |
| `createMeshCylindrical1D` | `eCylindrical_1D` (1.5) | $r$ | Insulated pipes, radial flow to a well |
| `createMeshSpherical1D` | `eSpherical_1D` (1.8) | $r$ | Cooling spheres, spherical catalyst pellets |
| `createMesh2D` | `eCartesian_2D` (2.0) | $(x, y)$ | Plates, cavities, 2D reservoirs |
| `createMeshCylindrical2D` | `eCylindrical_2D` (2.5) | $(r, z)$ | Axisymmetric cylindrical cores & columns |
| `createMeshRadial2D` | `eRadial_2D` (2.8) | $(r, \theta)$ | Half-rings, annuli, angular well sectors |
| `createMesh3D` | `eCartesian_3D` (3.0) | $(x, y, z)$ | Full 3D boxes & heterogeneous blocks |
| `createMeshCylindrical3D` | `eCylindrical_3D` (3.2) | $(r, \theta, z)$ | 3D pipes & cylindrical cores |
| `createMeshSpherical3D` | `eSpherical_3D` (3.5) | $(r, \theta, \phi)$ | Full 3D spherical shells |

:::{figure} ../figures/fig_06_coordinate_systems.png
:name: fig-coord-systems
:width: 100%

**Control volume geometry across coordinate systems:** In every coordinate system, FVM uses the exact same divergence law $\sum (A_f / V_P) J_f$; only the geometric ratio $a_f = A_f / V_P$ and arc-length scale factor $h$ change.
:::

### How CFVTool Implements All 9 Geometries Without Code Duplication

Inside `src/internal/GridGeometry.hpp`, every operator is written **once** using a compile-time metric template `StaticGeometry<Metric<Rank, Radial, Angular>>`:

| Axis & Coordinate System | Face-Area / Volume Ratio $a_f = A_f / V_P$ | Physical Length Scale $h$ |
|---|---|---|
| Cartesian $x, y, z$ (or cylindrical $z$) | $1 / \Delta$ | $1$ |
| Radial $r$ (Cylindrical 1D/2D/3D, Radial 2D) | $r_f / (r_P \Delta r)$ | $1$ |
| Radial $r$ (Spherical 1D) | $r_f^2 \,/\, \frac{1}{3}(r_e^3 - r_w^3)$ | $1$ |
| Radial $r$ (Spherical 3D) | $r_f^2 / (r_P^2 \Delta r)$ | $1$ |
| Azimuthal $\theta$ (Radial 2D, Cylindrical 3D) | $1 / (r_P \Delta\theta)$ | $r_P$ |
| Polar $\theta$ (Spherical 3D) | $\sin\theta_f / (r_P \sin\theta_P \Delta\theta)$ | $r_P$ |
| Azimuthal $\phi$ (Spherical 3D) | $1 / (r_P \sin\theta_P \Delta\phi)$ | $r_P \sin\theta_P$ |

With `withGeometry(mesh, ...)`, `mesh.Dimension` is checked **once** per operator call, and the C++17 compiler generates a separate loop for that exact coordinate system.

:::{dropdown} Student Self-Check: Spherical Shell Volume
Why does `eSpherical_1D` use $V_P = \frac{4}{3}\pi (r_e^3 - r_w^3)$ instead of the midpoint approximation $4\pi r_P^2 \Delta r$?

**Answer:** The midpoint formula is inaccurate near the center of a sphere. For the innermost cell $[0, \Delta r]$, the exact shell volume is $\frac{4}{3}\pi \Delta r^3$, whereas $4\pi (\Delta r/2)^2 \Delta r = \pi \Delta r^3$ is too small by **25%**. With the exact volume, `domainInt` gives the correct amount even at $r = 0$ (see `Examples/diffusion_1d_spherical_transient.cpp`).

The exact volume is *not* what makes the scheme conservative. Fluxes cancel at interior faces for any volume, as long as the operators and `cellVolume` use the same one. `eSpherical_3D` shows this: it uses the midpoint volume $r_P^2 \sin\theta_P\,\Delta r\,\Delta\theta\,\Delta\phi$ and still conserves $\phi$, but the volume of a full sphere with 4 x 6 x 8 cells is 0.4% too small. This error disappears as the mesh is refined.
:::
