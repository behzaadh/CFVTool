# Extending CFVTool & Visualizing Results

:::{admonition} Learning Objectives
:class: tip
- Write clean nonlinear Newton–Raphson and coupled PDE loops using CFVTool's field arithmetic (`FieldOperations.hpp`).
- Export single-field and multi-field `.vtu` files for **ParaView** (ASCII or binary) and inspect curved geometries in true physical $(x, y, z)$ coordinates.
- Optionally enable live interactive plots with **Qt Graphs**.
:::

## Field Arithmetic & Nonlinear Models

`src/fields/FieldOperations.hpp` provides elementwise operators on `CellVariable`, `FaceVariable`, and `CellVector` mirroring MATLAB's `.` operators:

```cpp
// Blend two rock types using an indicator field SF
auto krw0 = 0.3 * SF + 1.0 * (1.0 - SF);

// Compute Darcy velocity on faces from pressure field p
auto u_water = -lambda_w * gradientTerm(p);

// Apply any scalar C++ function cell-by-cell or face-by-face
auto krw_face = funceval(krw, sw_face, krw0, sor, swc, nw);
auto reaction = celleval([](double c) { return -0.5 * c * c; }, conc);

// Compute exact global integral over the physical domain (uses exact cell volumes!)
double total_mass = domainInt(conc);
```

:::{note}
Elementwise operations include ghost cells. Because unused 2D/3D corner ghosts are initialized to `0.0`, dividing two fields (`a / b`) can leave `NaN` in corner ghosts. Discretization operators never read corner ghosts, and `interiorValues(phi)` strips them out automatically—always compute error norms, min/max, and means on `interiorValues(phi)`!
:::

## Writing Nonlinear Newton–Raphson Loops

For nonlinear PDEs such as two-phase porous media flow (`Examples/two_phase_flow.hpp`) or phase change (`Examples/phase_change_enthalpy.cpp`), CFVTool supports implicit Newton iteration cleanly:

1. Start from the previous time step $\phi^{(0)} = \phi^n$.
2. Evaluate nonlinear coefficients (e.g., $\mathcal{D}(\phi^{(k)})$, relative permeability $k_r(S_w^{(k)})$) and residual $\mathbf{R}(\phi^{(k)})$.
3. Assemble the Jacobian matrix $\mathbf{J}$ using `diffusionTerm`, `convectionUpwindTerm`, `linearSourceTerm`, `transientTerm`, and `blockMatrix`.
4. Solve $\mathbf{J}\,\Delta\boldsymbol{\phi} = -\mathbf{R}$ with `solvePDE` or `solveBlockPDE` inside a `try / catch (std::runtime_error&)` block (reducing $\Delta t$ if a step fails to converge!).
5. Update $\phi^{(k+1)} = \phi^{(k)} + \Delta\phi$ until $\|\Delta\phi\|_\infty < \text{tol}$.

## Visualizing Results in ParaView (`VtuWriter`)

CFVTool writes standard **VTK XML UnstructuredGrid (`.vtu`)** files directly—no VTK library dependency required! Every coordinate system is mapped to its true physical 3D shape:

- `Radial2D` $(r, \theta)$ $\rightarrow$ $x = r\cos\theta,\; y = r\sin\theta$ (renders as a true ring/annulus!).
- `Cylindrical3D` $(r, \theta, z)$ $\rightarrow$ true 3D cylinder!
- `Spherical3D` $(r, \theta, \phi)$ $\rightarrow$ true 3D spherical shell!

### Single-Field Quick Export

```cpp
// ASCII (human-readable, 10 significant digits)
exportVtu(mesh, phi, "output/result.vtu");

// Binary (base64 little-endian double precision, faster in ParaView)
exportVtu(mesh, phi, "output/result.vtu", VtuFormat::Binary);
```

### Multi-Field Export (e.g., Velocity, Pressure, Permeability in One File)

```cpp
VtuWriter writer("output/flow.vtu", VtuFormat::Binary);
writer.writeGrid(mesh);
writer.writeCellScalar("pressure", p);
writer.writeCellScalar("saturation", sw);
writer.writeCellScalar("permeability", k);
writer.close();
```

In **ParaView**: choose **File → Open**, select your `.vtu` file, click **Apply**, and pick your field from the toolbar dropdown!

:::{tip}
Make sure the target output directory (e.g. `output/`) already exists before calling `exportVtu` or `VtuWriter`—otherwise CFVTool throws `std::runtime_error`.
:::

## Optional Live Plotting with Qt Graphs

If you have Qt 6.8+ installed, configure with `-DCFVTOOL_ENABLE_QT_GRAPHS=ON` and link against `CFVToolQtGraphs`:

```cpp
#include "visualization/qt/QtGraphsViewer.hpp"

CFVTool::showScalarFieldQt(mesh, phi, "Temperature [K]");
```

1D fields open as interactive line plots; 2D fields (and mid-slices of 3D fields) open as rotatable 3D surfaces!
