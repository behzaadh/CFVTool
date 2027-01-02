# CFVTool — Finite Volume Method in C++

**CFVTool** is a structured-grid finite-volume library for convection–diffusion transport PDEs. It is a C++17 port of the MATLAB FVTool toolbox, using Eigen for sparse linear algebra.

This documentation is written as a **self-contained book**: start here, follow the chapters in order, and cross-reference the API pages generated from `src/`.

---

## Governing equation

$$
\alpha \frac{\partial\phi}{\partial t} +
\nabla\cdot(\mathbf{u} \phi) +
\nabla\cdot(-\mathcal{D}\nabla\phi) +
\beta \phi + \gamma = 0
$$

| Term | API |
|------|-----|
| Transient | `transientTerm` |
| Convection | `convectionTerm`, `convectionUpwindTerm`, `convectionTvdTerm` |
| Diffusion | `diffusionTerm` + `harmonicMean` |
| Linear / constant source | `linearSourceTerm`, `constantSourceTerm` |
| Boundaries | `boundaryCondition` |
| Solve | `solvePDE`, `PDESolver`, `solveExplicitPDE` |

---

## Table of contents

### Part I — Theory and concepts

1. [Finite Volume Fundamentals](fv_fundamentals.md) — control volumes, conservation, semi-discrete form
2. [Mesh and Indexing](mesh_and_indexing.md) — `MeshStructure`, ghost cells, $G(i,j)$ indexing
3. [Mesh geometry tags](mesh_types.md) — geometry dimension tags (`eCartesian_2D`, …)
4. [Field Variables and Averaging](fields.md) — `CellVariable`, `FaceVariable`, harmonic mean
5. [Boundary Conditions](boundary_conditions.md) — Robin form $A \partial\phi/\partial x + B\phi = C$

### Part II — Discretization and solution

6. [Discretization Operators](discretization_operators.md) — stencil formulas for each term
7. [Sparse Matrix Assembly](sparse_assembly.md) — how the matrices are built
8. [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) — end-to-end workflow and examples

### Part III — Practice

9. [Diffusion tutorial](tutorial_diffusion.md) — minimal 1D diffusion walkthrough
10. [Visualization with VTK XML](visualization.md) — VTK XML output and ParaView

### Part IV — Source code map

| Directory | Role | Doxygen group |
|-----------|------|---------------|
| `src/cfvtool.h`, `cfvtool.cpp` | Mesh + BC API | [cfvtool_mesh](../src/cfvtool.h), [cfvtool_boundary](../src/cfvtool.h) |
| `src/CFVTool_global.h` | Dimension constants | [cfvtool_core](../src/CFVTool_global.h) |
| `src/fields/` | Field variables | [cfvtool_fields](../src/fields/FieldVariables.hpp) |
| `src/boundary/` | BC matrix assembly | [cfvtool_boundary](../src/cfvtool.h) |
| `src/discretization/` | PDE operators | [cfvtool_discretization](../src/discretization/Discretization.hpp) |
| `src/solvers/` | Linear solve | [cfvtool_solvers](../src/solvers/SolvePDE.hpp) |
| `src/visualization/` | VTU writer | [cfvtool_visualization](../src/visualization/VtuWriter.hpp) |
| `src/internal/` | Indexing, metric factors and matrix assembly | (internal helpers) |

See also [Source code map](code_map.md) for file-to-concept mapping.

---

## Quick start

```cpp
#include "cfvtool.h"
using namespace CFVTool;

auto m  = createMesh1D(20, 50.0);
auto BC = createBC(m.MS);
BC.Left.A(0,0)  = 0; BC.Left.B(0,0)  = 1; BC.Left.C(0,0)  = 1;
BC.Right.A(0,0) = 0; BC.Right.B(0,0) = 1; BC.Right.C(0,0) = 0;

auto Dface = harmonicMean(createCellVariable(m.MS, 1.0));
auto bc    = boundaryCondition(BC);
SpMat Mtotal = diffusionTerm(Dface) + std::get<0>(bc);
auto phi = solvePDE(m.MS, Mtotal, std::get<1>(bc));
exportVtu(m.MS, phi, "output/diffusion.vtu");
```

Build: `cmake -B build -S . && cmake --build build --config Release`  
Tests: `ctest --test-dir build -C Release`  
Docs: `cmake --build build --target doc` (requires Doxygen)

---

## Dependencies

- **C++17** compiler
- **Eigen 5** — unzip `3rdParty/eigen-5.0.0.zip` into `3rdParty/eigen-5.0.0/`
- **Google Test** — fetched automatically for unit tests
- **Doxygen** — optional, for this documentation

Examples live in `Examples/`.
