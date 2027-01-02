# Discretization Operators

Each function in `discretization/Discretization.cpp` builds a sparse matrix from a finite-volume stencil. All matrices have dimension $(N_{\mathrm{tot}}\times N_{\mathrm{tot}})$ where $N_{\mathrm{tot}}=\prod (N_d+2)$ over active dimensions.

## Diffusion $\nabla\cdot(D\nabla\phi)$

### 1D Cartesian

For interior cell $P$ with east face $E$ and west face $W$:

$$
\frac{1}{\Delta x_P}\left[
D_e\frac{\phi_E-\phi_P}{\Delta x_e} -
D_w\frac{\phi_P-\phi_W}{\Delta x_w}
\right]
$$

Coefficients (row $P$):

$$
a_W = \frac{D_w}{\Delta x_w \Delta x_P},\quad
a_E = \frac{D_e}{\Delta x_e \Delta x_P},\quad
a_P = -(a_W+a_E)
$$

Face distances $\Delta x_e,\Delta x_w$ are half-sum averages from `Cellsize`.

### 2D

Adds $y$-fluxes with `Yvalue` on north/south faces. Five-point stencil:

$$
a_P\phi_P + a_W\phi_W + a_E\phi_E + a_S\phi_S + a_N\phi_N = 0
$$

### Cylindrical and radial

Volume factor $r_P$ and face radius $r_f$:

$$
a_E = \frac{r_{f,e} D_e}{r_P \Delta x_e \Delta x_P},\quad
a_W = \frac{r_{f,w} D_w}{r_P \Delta x_w \Delta x_P}
$$

### Spherical 1D

Cell volume $V_P=\frac13(r_{e}^3-r_w^3)$, face area $\propto r_f^2$.

## Convection $\nabla\cdot(\mathbf{u}\phi)$

### Central difference

Face flux $u_f\phi_f$ with $\phi_f\approx(\phi_P+\phi_E)/2$:

$$
\frac{1}{\Delta x_P}\left[u_e\frac{\phi_P+\phi_E}{2} - u_w\frac{\phi_W+\phi_P}{2}\right]
$$

Algebra gives coefficients (see `convectionTerm2D.m` in MATLAB reference):

$$
a_W = -\frac{u_w}{\Delta x_P+\Delta x_W},\quad
a_E = \frac{u_e}{\Delta x_P+\Delta x_E},\quad
a_P = \frac{u_e\Delta x_E - u_w\Delta x_W}{\Delta x_P(\Delta x_P+\Delta x_E)}
$$

In 2D and 3D, `convectionTerm` sums $x$ and $y$ contributions (`Mx + My` in MATLAB).

### Upwind

Uses one-sided face values: for $u_e \gt 0$, $\phi_f=\phi_P$. Produces non-symmetric matrices; more stable for advection-dominated flows.

### TVD

Adds flux limiter $\psi(r)$ (MinMod, Van Leer, SUPERBEE in `fluxLimiterValue`) for monotonicity-preserving higher-resolution schemes.

## Transient (`transientTerm`)

Implicit Euler for $\alpha\partial\phi/\partial t$:

$$
\frac{\alpha}{\Delta t}(\phi^{n+1}-\phi^n) \Rightarrow
M_{PP} \mathrel{+}= \frac{\alpha}{\Delta t},\quad
b_P \mathrel{+}= \frac{\alpha}{\Delta t}\phi_P^n
$$

Returns `(SpMat, VectorXd)` like boundary conditions. $\alpha$ is a number or a `CellVariable`, for example porosity or heat capacity.

## Cell-centred gradient (`gradientCellTerm`)

`gradientTerm` gives the gradient on faces. `gradientCellTerm` gives it at cell centres, from face values interpolated by `linearMean`:

$$
\left(\nabla\phi\right)_P = \frac{\phi_e-\phi_w}{h \Delta x_P}
$$

where $h$ converts an angle to a length. The result is a `CellVector`.

## Pressure-velocity coupling (`RhieChow`)

On a collocated grid, averaging the cell velocities to the faces hides a checkerboard pressure. `RhieChow` adds the difference between the averaged cell gradient and the face gradient of the pressure:

$$
u_f = \overline{u}_f + \frac{V}{\overline{a_P}}\left(\overline{\frac{\partial p}{\partial x}}-\left.\frac{\partial p}{\partial x}\right|_f\right)
$$

It works on Cartesian 2D meshes and assumes that no flow crosses the domain boundary. The correction applies to every interior face; MATLAB `RhieChow.m` leaves it out next to the walls parallel to the velocity component. See `Examples/lid_driven_cavity.cpp`.

## Convection schemes

| Function | Scheme | Returns |
|----------|--------|---------|
| `convectionTerm` | central difference (all geometries) | `SpMat` |
| `convectionUpwindTerm` | first-order upwind (all geometries) | `SpMat` |
| `convectionTvdTerm` | TVD deferred correction (all geometries) | `(SpMat, VectorXd)` |
| `convectionTvdRHS` | TVD higher-order RHS only | `VectorXd` |

TVD reconstruction relies on a flux limiter $\psi(r)$ chosen via `fluxLimiter("SUPERBEE" | "VanLeer" | "MinMod" | "MUSCL" | …)`. Upper and lower case are the same, and an unknown name throws `std::invalid_argument`. The argument $r$ is the upstream difference divided by the downstream difference; `CHARM`, `HCUS`, `HQUICK`, `Koren` and `smart` are converted to this definition, so they differ from MATLAB FVTool. Because the limited correction depends on $\phi$, TVD solves are iterated (deferred correction): the limiter term is evaluated from the previous iterate and moved to the RHS.

## Face averaging (utilities)

`harmonicMean`, `arithmeticMean`, `geometricMean`, `linearMean` convert a `CellVariable` to a `FaceVariable`; `upwindMean` / `tvdMean` additionally use the face velocity to pick the upstream value.

## Sources

| Function | Term | Matrix / vector |
|----------|------|-----------------|
| `linearSourceTerm(k)` | $k \phi$ | diagonal from interior values of field $k$ (1D/2D/3D) |
| `linearSourceTerm(mesh, beta)` | $\beta\phi$ | constant-coefficient diagonal |
| `constantSourceTerm(mesh, gamma)` | $\gamma$ | uniform dense RHS vector |
| `constantSourceTerm(phi)` | explicit $\phi$ | RHS from interior cell values |

## Calculus

| Function | Meaning | Returns |
|----------|---------|---------|
| `gradientTerm` | face gradient $\nabla\phi$ from ghost-augmented field | `FaceVariable` |
| `divergenceTerm` | $\nabla\cdot\mathbf{F}$ of a face flux | `VectorXd` (RHS) |
| `ddtTerm` | $(\phi-\phi_{old})/\Delta t$ as a cell field | `CellVariable` |

## Assembly pattern

All operators use `internal::stencilMatrix` (see [Sparse Matrix Assembly](sparse_assembly.md)). **Never** use `coeffRef` in loops over large grids.

## Geometry factors

Every operator is written once, as a sum over the mesh axes. The geometry enters only through the factors from `internal::StaticGeometry`. `internal::withGeometry` selects it once per operator from `Domain.Dimension`:

| Axis | Face area / cell volume | Length per coordinate unit |
|------|-------------------------|----------------------------|
| $x,y,z$, or $z$ in cylindrical meshes | $1/\Delta$ | 1 |
| $r$, cylindrical and radial | $r_f/(r_P\Delta r)$ | 1 |
| $r$, spherical 1D | $r_f^2/\frac13(r_e^3-r_w^3)$ | 1 |
| $r$, spherical 3D | $r_f^2/(r_P^2\Delta r)$ | 1 |
| $\theta$, radial 2D and cylindrical 3D | $1/(r_P\Delta\theta)$ | $r_P$ |
| $\theta$, spherical 3D | $\sin\theta_f/(r_P\sin\theta_P\Delta\theta)$ | $r_P$ |
| $\phi$, spherical 3D | $1/(r_P\sin\theta_P\Delta\phi)$ | $r_P\sin\theta_P$ |

## Combining operators

**Sign convention.** `diffusionTerm` assembles $+\nabla\cdot(D\nabla\phi)$. For the steady convection–diffusion balance $\nabla\cdot(\mathbf{u}\phi)=\nabla\cdot(D\nabla\phi)$ the diffusion block therefore enters with a **minus** sign, and for backward-Euler transients the diffusion block is subtracted from the transient block ($M_{trans}-M_{diff}$).

```cpp
SpMat Mdiff = diffusionTerm(Dface);
SpMat Mconv = convectionTerm(uface);
auto [Mbc, bbc] = boundaryCondition(BC);
SpMat Mtotal = Mconv - Mdiff + Mbc;   // note: -Mdiff
VectorXd b = bbc;
auto phi = solvePDE(mesh, Mtotal, b);
```

**Important:** build `Mtotal` in one expression or named temporaries. Nested temporaries with `std::get` inside long expressions can cause undefined behavior on some compilers.
