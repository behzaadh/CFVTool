# Visualization with VTK XML {#visualization}

CFVTool writes **VTK XML structured grids** without linking the VTK library. Implementation: `visualization/VtuWriter.cpp`. Axis-aligned meshes use a `RectilinearGrid`; curved coordinate systems are mapped to physical \((x,y,z)\) points and use a `StructuredGrid` so the annulus / cylinder / sphere renders with its true shape.

## exportVtu (simplest API)

```cpp
exportVtu(mesh, cellVariable, "output/field.vtu");                  // ASCII
exportVtu(mesh, cellVariable, "output/field.vtu", VtuFormat::Binary); // base64 binary
```

Creates the file, writes grid + scalar field, closes. The VTK grid type is chosen automatically from the mesh geometry.

## VtuWriter (multi-field)

```cpp
VtuWriter w("output/result.vtu", VtuFormat::Binary);
w.writeGrid(mesh);                       // auto-selects rectilinear vs structured
w.writeCellScalar("temperature", phi);
w.writeCellScalar("pressure", psi);
w.close();
```

## File format

Root element `VTKFile type="RectilinearGrid"` or `type="StructuredGrid"`, `version="1.0"`, `header_type="UInt64"`.

- **RectilinearGrid** — `XCoordinates`, `YCoordinates`, `ZCoordinates` are the cell-boundary positions taken from `Facecenters`.
- **StructuredGrid** — a `Points` array (`NumberOfComponents="3"`) holds the physical node coordinates computed from the radial/angular coordinates.
- `CellData` — one `DataArray` per field, `NumberOfComponents="1"`.
- Encoding is either `format="ascii"` (space-separated doubles) or `format="binary"` (a single base64 block of `UInt64` byte-count header + little-endian `Float64` payload — no external compression).

ParaView: **File → Open** → select the file → **Apply**.

## Supported geometries

| Mesh (`Dimension`) | VTK grid | Point mapping |
|--------------------|----------|---------------|
| Cartesian 1D/2D/3D | RectilinearGrid | axes from `Facecenters` |
| Cylindrical 1D / Spherical 1D | RectilinearGrid | radial line |
| Cylindrical 2D \((r,z)\) | RectilinearGrid | axisymmetric slice (already rectangular) |
| Radial 2D \((r,\theta)\) | StructuredGrid | \(x=r\cos\theta,\; y=r\sin\theta\) |
| Cylindrical 3D \((r,\theta,z)\) | StructuredGrid | \(x=r\cos\theta,\; y=r\sin\theta,\; z=z\) |
| Spherical 3D \((r,\theta,\phi)\) | StructuredGrid | \(x=r\sin\theta\cos\phi,\; y=r\sin\theta\sin\phi,\; z=r\cos\theta\) |

1D / 2D problems are written as degenerate grids (unit thickness in unused directions, one cell deep).

## Cell data layout

Only **interior** cells are exported (ghost cells are dropped), so the cell/point counts are VTK-correct. Scalars are listed in VTK cell order (\(i\) fastest, then \(j\), then \(k\)), matching `interiorValues(phi)`.

## MATLAB mapping

| MATLAB FVTool | CFVTool |
|---------------|---------|
| `visualizeCells(phi)` | `writeCellScalar` / `exportVtu` |
| `visualizeCellVectors(v)` | `writeCellVector` (when used) |
| `visualizeMesh(m)` | `writeGrid` / `writeRectilinearGrid` / `writeStructuredGrid` |

See `Examples/*/output/` after running tutorials.

## Qt Graphs (optional, interactive)

Enable at configure time:

```bash
cmake -B build -S . -DCFVTOOL_ENABLE_QT_GRAPHS=ON -DCMAKE_PREFIX_PATH=<Qt-install>
```

This builds `CFVToolQtGraphs` with `showScalarFieldQt(mesh, field, title)`:

| Mesh | Plot |
|------|------|
| 1D | Qt Graphs `LineSeries` (\(\phi\) vs \(x\)) |
| 2D | One `LineSeries` per row (\(\phi\) vs \(x\) at each \(y\)) |

Header: `visualization/qt/QtGraphsViewer.hpp`. VTK export remains available when Qt is off.
