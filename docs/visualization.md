# Visualization with VTK XML {#visualization}

CFVTool writes **VTK XML `.vtu` files** without linking the VTK library. Implementation: `visualization/VtuWriter.cpp`. Every mesh is written as an `UnstructuredGrid` of hexahedra; curved coordinate systems are mapped to physical \((x,y,z)\) points so the annulus / cylinder / sphere renders with its true shape.

## exportVtu (simplest API)

```cpp
exportVtu(mesh, cellVariable, "output/field.vtu");                    // ASCII (default)
exportVtu(mesh, cellVariable, "output/field.vtu", VtuFormat::Binary); // binary
```

Creates the file, writes grid + scalar field (named `phi`), closes.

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
| Cylindrical 2D \((r,z)\) | axisymmetric slice (already rectangular) |
| Radial 2D \((r,\theta)\) | \(x=r\cos\theta,\; y=r\sin\theta\) |
| Cylindrical 3D \((r,\theta,z)\) | \(x=r\cos\theta,\; y=r\sin\theta,\; z=z\) |
| Spherical 3D \((r,\theta,\phi)\) | \(x=r\sin\theta\cos\phi,\; y=r\sin\theta\sin\phi,\; z=r\cos\theta\) |

1D / 2D problems are written one cell deep, with unit thickness in the unused directions.

## Cell data layout

Only **interior** cells are exported (ghost cells are dropped), so the cell/point counts are VTK-correct. Scalars are listed in VTK cell order (\(i\) fastest, then \(j\), then \(k\)), matching `interiorValues(phi)`.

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

This builds `CFVToolQtGraphs` with `showScalarFieldQt(mesh, field, title)`:

| Mesh | Plot |
|------|------|
| 1D | Qt Graphs `LineSeries` (\(\phi\) vs \(x\)) |
| 2D | One `LineSeries` per row (\(\phi\) vs \(x\) at each \(y\)) |

Header: `visualization/qt/QtGraphsViewer.hpp`. VTK export remains available when Qt is off.
