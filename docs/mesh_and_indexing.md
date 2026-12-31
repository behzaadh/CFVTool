# Mesh and Indexing {#mesh_and_indexing}

CFVTool uses **structured** meshes: tensor-product grids in Cartesian or curvilinear coordinates. All geometry is stored in `MeshStructure` (see @ref mesh).

## MeshStructure contents

| Member | Meaning |
|--------|---------|
| `Dimension` | Geometry tag (`eCartesian_2D`, …) — see @ref mesh_types |
| `Dims` | `(Nx, Ny, Nz)` interior cell counts |
| `Cellsize` | Width of each cell **including ghost layer** |
| `Cellcenters` | Physical coordinates of cell centers |
| `Facecenters` | Physical coordinates of face centers |
| `Corners`, `Edges` | Topology helpers for BC assembly |

Ghost cells extend the index range by one on each side. For \(N_x\) interior cells in 1D there are \(N_x+2\) stored cell centers: indices \(0\) and \(N_x+1\) are ghosts; \(1\ldots N_x\) are interior.

## 1D uniform mesh example

`createMesh1D(Nx, Lx)` sets \(\Delta x = L_x/N_x\):

- Face \(i\) at \(x_{f,i} = i\,\Delta x\) for \(i=0\ldots N_x\)
- Cell center \(P_i\) at \(x_{P,i} = (i-\tfrac12)\Delta x\) for \(i=1\ldots N_x\)

## 2D linear index \(G(i,j)\)

Internal code maps 2D indices \((i,j)\) to a row in the sparse matrix (column-major, 0-based):

\f[
G(i,j) = i + j\,(N_x+2), \qquad 0 \le i < N_x+2,\; 0 \le j < N_y+2
\f]

Implemented in `internal::lin2D(i, j, Nx)` (`GridIndex.hpp`). The 3D analogue is `lin3D(i,j,k,Nx,Ny)`.

**MATLAB compatibility:** the original FVTool toolbox numbers \(G\) from 1; C++ uses 0-based indices but the **stencil pattern is identical**.

## Face variable layout (2D)

| Array | Size | Location |
|-------|------|----------|
| `FaceVariable::Xvalue` | \((N_x+1)\times N_y\) | vertical faces, \(x\)-flux |
| `FaceVariable::Yvalue` | \(N_x\times(N_y+1)\) | horizontal faces, \(y\)-flux |
| `FaceVariable::Zvalue` | used in 3D | \(z\)-flux |

## Cell size arrays

`Cellsize.X` has length \(N_x+2\). Entry `X[k]` is the width of column \(k\) in index space (ghost columns included). For uniform meshes all entries equal \(\Delta x\).

Non-uniform meshes: pass face-center vectors to `createMesh1D(xFaces)` etc.; cell sizes are face-to-face differences.

## Creating meshes

| Function | Geometry |
|----------|----------|
| `createMesh1D` | Cartesian line |
| `createMesh2D` | Cartesian plane |
| `createMesh3D` | Cartesian box |
| `createMeshCylindrical1D` | Axisymmetric \(r\) |
| `createMeshSpherical1D` | Spherical \(r\) |
| `createMeshCylindrical2D` | \((r,z)\) |
| `createMeshRadial2D` | \((r,\theta)\) |
| `createMeshCylindrical3D` | \((r,z,\theta)\) |
| `createMeshSpherical3D` | \((r,\theta,\phi)\) |

Each constructor fills `MS` (`MeshStructure`) inside a `createMesh*` wrapper struct.

## Metric factors (curvilinear 1D)

**Cylindrical** (\(r\)-coordinate): cell volume \(\propto r_P\,\Delta r\), face area \(\propto r_f\). `diffusionTermCylindrical1D` uses `Facecenters` and `Cellcenters` for \(r_f\), \(r_P\).

**Spherical** (\(r\)): volume \(\frac13(r_{e}^3-r_w^3)\), face area \(\propto r_f^2\). See `diffusionTermSpherical1D`.

## Visualization grid

`VtuWriter::writeGrid` exports `Facecenters` as VTK node coordinates: Cartesian and axisymmetric \((r,z)\) meshes become a `RectilinearGrid`, while radial, cylindrical-3D and spherical-3D meshes are mapped to physical points and written as a `StructuredGrid`. ASCII and binary encodings are both supported. See @ref visualization.
