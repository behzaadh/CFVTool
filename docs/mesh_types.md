# Mesh geometry tags

`MeshStructure::Dimension` selects discretization and BC dispatchers. Constants are defined in `CFVTool_global.h` ([cfvtool_core](../src/CFVTool_global.h)).

| Constant | Value | Geometry | Typical use |
|----------|-------|----------|-------------|
| `eCartesian_1D` | 1.0 | Line $x$ | 1D diffusion, channels |
| `eCylindrical_1D` | 1.5 | Axisymmetric $r$ | radial heat pipe |
| `eSpherical_1D` | 1.8 | Spherical $r$ | sphere cooling |
| `eCartesian_2D` | 2.0 | Plane $x,y$ | plates, 2D flow |
| `eCylindrical_2D` | 2.5 | $(r,z)$ axisymmetric | furnace cross-section |
| `eRadial_2D` | 2.8 | Polar $(r,\theta)$ | disk, well pattern |
| `eCartesian_3D` | 3.0 | Box $x,y,z$ | 3D volume |
| `eCylindrical_3D` | 3.2 | Cylindrical $(r,\theta,z)$ | 3D pipe |
| `eSpherical_3D` | 3.5 | Spherical $(r,\theta,\phi)$ | 3D sphere |

## Dispatch rule

Functions such as `diffusionTerm`, `convectionTerm`, `boundaryCondition`, and `cellBoundary` compare `Dimension` with `dimIs(d, tag)` (floating-point safe equality).

## Creating meshes

Each row has a matching `createMesh*` constructor — see [Mesh and Indexing](mesh_and_indexing.md).

**Note:** `createMeshCylindrical1D` must use `eCylindrical_1D` (1.5), not the spherical tag (1.8).

## Metric factors

Curvilinear tags activate modified face areas and cell volumes in diffusion operators. Convection on non-Cartesian grids may use simplified central schemes; verify results against MATLAB gold tests for production cases.
