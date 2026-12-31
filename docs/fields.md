# Field Variables and Averaging {#fields}

Fields carry both **values** and a pointer to the mesh (`Domain`). See `FieldVariables.hpp` and @ref cfvtool_fields.

## CellVariable

Stores \(\phi\) at cell centers in `Value`:

- **1D:** matrix size \((N_x+2)\times 1\)
- **2D:** \((N_x+2)\times(N_y+2)\)
- **3D:** flattened vector of length \((N_x+2)(N_y+2)(N_z+2)\)

`createCellVariable(mesh, val)` fills interior cells with `val` and pads ghosts via `cellBoundary`.

## FaceVariable

Stores flux-related quantities on faces:

- `Xvalue` — east/west faces ( \(x\)-normal flux )
- `Yvalue` — north/south faces
- `Zvalue` — front/back faces (3D)

`createFaceVariable(mesh, u)` creates a constant velocity field for tutorials.

## CellVector

Vector fields \((\phi_x,\phi_y,\phi_z)\) at cell centers. Used by `divergenceTerm` (calculus module).

## Ghost cells and cellBoundary

Boundary conditions are not applied by directly overwriting `Value`. Instead `cellBoundary` computes ghost values from interior data and the Robin coefficients in `BoundaryCondition`.

For a left boundary in 1D the ghost \(\phi_0\) is derived from

\f[
A\,\frac{\phi_1-\phi_0}{\Delta x} + B\,\frac{\phi_0+\phi_1}{2} = C
\f]

Solving for \(\phi_0\):

\f[
\phi_0 = \frac{C - \phi_1\,(A/\Delta x + B/2)}{-A/\Delta x + B/2}
\f]

(`cellBoundary` in `FieldVariables.cpp`).

Periodic boundaries copy the opposite interior value into the ghost.

## Harmonic mean (diffusion)

When diffusivity varies between cells, arithmetic averaging of \(D\) at the face violates flux continuity. CFVTool uses the **harmonic mean** between neighbors \(P\) and \(E\):

\f[
D_f = \frac{D_P D_E\,(\Delta x_P+\Delta x_E)}{D_E\,\Delta x_P + D_P\,\Delta x_E}
\f]

For uniform \(\Delta x\) and constant \(D\), \(D_f = D\). Implementation: `harmonicPair` in `FieldVariables.cpp`, exposed as `harmonicMean(phi)`.

## Upwind and TVD means (convection)

For scalar convection \(\nabla\cdot(\mathbf{u}\phi)\) with non-uniform \(\phi\), face values may use:

- **Upwind:** pick upstream cell value (`upwindMean`)
- **TVD:** limited slope reconstruction (`tvdMean` + `fluxLimiter` in `Discretization.cpp`)

Central differencing (`convectionTerm`) uses a different discretization and does not call these averages.

## interiorValues

Returns the interior block without ghost layers — useful after `solvePDE` when exporting or plotting.

## Field arithmetic

`FieldOperations.hpp` gives cell fields, face fields and cell vectors the elementwise operators of the MATLAB classes. Both operands are fields of the same type, or one is a number:

```cpp
auto krw0   = 0.3 * SF + 1.0 * (1 - SF);          // blend two rock types
auto uw     = -lambda_w * gradientTerm(p);        // Darcy velocity on faces
auto mobile = (sw > 0.1) & (sw < 0.9);            // 0/1 field, not a bool
```

| MATLAB | C++ |
|--------|-----|
| `.*` `./` `.^` | `*` `/` `pow(a, b)` |
| `&` `\|` `~` | `&` `\|` `!` |
| `funceval(f, a, b)` on faces | `funceval(f, a, b)` |
| `celleval(f, a, b)` on cells | `celleval(f, a, b)` |

`f` receives one `double` per argument, and any argument after the first may be a plain number. Use a lambda to call a function that has default arguments, such as `pc_drain`.

Operations include ghost values. Corner ghosts are always zero, so `a / b` leaves NaN there. No operator reads them, but take norms over `interiorValues`.

## Volumes and integrals

`cellVolume(mesh)` returns the volume of every cell and `domainInt(phi)` the sum of value times volume. The volumes are the ones used by `divergenceTerm`, so the integral of a divergence equals the net boundary flux. For `Spherical1D` this is the exact shell volume; MATLAB `cellVolume.m` uses the midpoint value \(4\pi r_P^2\Delta r\) there.

## Typical workflow

```cpp
auto phi  = createCellVariable(mesh, 0.0);      // initial field
auto D    = createCellVariable(mesh, 1.0);      // cell diffusivity
auto Df   = harmonicMean(D);                    // face diffusivity
auto u    = createFaceVariable(mesh, 0.5);      // face velocity
```
