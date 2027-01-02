# Visualization with VTK XML

CFVTool writes **VTK XML `.vtu` files** without linking the VTK library. Implementation: `visualization/VtuWriter.cpp`. Every mesh is written as an `UnstructuredGrid` of hexahedra; curved coordinate systems are mapped to physical $(x,y,z)$ points so the annulus / cylinder / sphere renders with its true shape.

## exportVtu (simplest API)

```cpp
exportVtu(mesh, cellVariable, "output/field.vtu");                    // ASCII (default)
exportVtu(mesh, cellVariable, "output/field.vtu", VtuFormat::Binary); // binary
```

Creates the file, writes grid + scalar field (named `phi`), closes. The folder must exist: otherwise `exportVtu` and `VtuWriter` throw a `std::runtime_error`.

| Option | Use it for |
|--------|------------|
| `VtuFormat::Ascii` (default) | Files you want to read or compare as text. Values have 10 significant digits. |
| `VtuFormat::Binary` | Full double precision and faster loading in ParaView. The file is not smaller, because the data is base64 text. |

## VtuWriter (multi-field)

```cpp
VtuWriter w("output/result.vtu", VtuFormat::Binary); // leave out the format for ASCII
w.writeGrid(mesh);
w.writeCellScalar("temperature", phi);
w.writeCellScalar("pressure", psi);
w.close();
```

## File format

Root element `VTKFile type="UnstructuredGrid"`, `version="1.0"`, `header_type="UInt64"`.

- `Points` holds the physical node coordinates (`NumberOfComponents="3"`), computed from the cell-boundary positions in `Facecenters`.
- `Cells` holds `connectivity`, `offsets` and `types`, with one hexahedron (VTK type 12) per cell.
- `CellData` — one `DataArray` per field, `NumberOfComponents="1"`.
- Encoding is either `format="ascii"` (space-separated numbers) or `format="binary"` (a single base64 block of `UInt64` byte-count header + little-endian payload — no external compression).

ParaView: **File → Open** → select the file → **Apply**.

## Supported geometries

| Mesh (`Dimension`) | Point mapping |
|--------------------|---------------|
| Cartesian 1D/2D/3D | axes from `Facecenters` |
| Cylindrical 1D / Spherical 1D | radial line |
| Cylindrical 2D $(r,z)$ | axisymmetric slice (already rectangular) |
| Radial 2D $(r,\theta)$ | $x=r\cos\theta,\quad y=r\sin\theta$ |
| Cylindrical 3D $(r,\theta,z)$ | $x=r\cos\theta,\quad y=r\sin\theta,\quad z=z$ |
| Spherical 3D $(r,\theta,\phi)$ | $x=r\sin\theta\cos\phi,\quad y=r\sin\theta\sin\phi,\quad z=r\cos\theta$ |

1D / 2D problems are written one cell deep, with unit thickness in the unused directions.

## Cell data layout

Only **interior** cells are exported (ghost cells are dropped), so the cell/point counts are VTK-correct. Scalars are listed in VTK cell order ($i$ fastest, then $j$, then $k$), matching `interiorValues(phi)`.

## MATLAB mapping

| MATLAB FVTool | CFVTool |
|---------------|---------|
| `visualizeCells(phi)` | `writeCellScalar` / `exportVtu` |
| `visualizeCellVectors(v)` | `writeCellVector` (when used) |
| `visualizeMesh(m)` | `writeGrid` |

See `Examples/*/output/` after running tutorials.

## Qt Graphs (optional, interactive)

Enable at configure time:

```bash
cmake -B build -S . -DCFVTOOL_ENABLE_QT_GRAPHS=ON -DCMAKE_PREFIX_PATH=<Qt-install>
```

On Ubuntu 26.04, the Qt of the system is new enough and `CMAKE_PREFIX_PATH` is not needed:

```bash
sudo apt install qt6-graphs-dev qt6-declarative-dev qt6-quick3d-dev
```

Link your program to `CFVToolQtGraphs` and show a field:

```cpp
#include "visualization/qt/QtGraphsViewer.hpp"

CFVTool::showScalarFieldQt(mesh, phi, "My field");
```

The window stays open until you close it. A fourth argument, `QtPlotStyle::Line1D` or `QtPlotStyle::Surface2D`, replaces the automatic choice:

| Mesh | Plot |
|------|------|
| 1D | Line: $\phi$ against $x$ |
| 2D | 3D surface: height and colour show $\phi$. Drag with the right mouse button to turn it, and use the wheel to zoom. |
| 3D | The same surface for the layer in the middle of the third direction |

On curved meshes the axes are the coordinates of the mesh, for example $r$ and $\theta$. The 3D surface needs a graphics driver; it stays empty with `QT_QPA_PLATFORM=offscreen`.

The examples `qt_graphs_diffusion_1d` and `qt_graphs_diffusion_2d` open a window when the environment variable `CFVTOOL_QT_SHOW` is 1. VTK export does not need Qt.
