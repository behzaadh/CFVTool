# CFVTool — Finite Volume Method in C++ {#mainpage}

**CFVTool** is a structured-grid finite-volume library for convection–diffusion transport PDEs. It is a C++17 port of the MATLAB FVTool toolbox, using Eigen for sparse linear algebra.

This documentation is written as a **self-contained book**: start here, follow the chapters in order, and cross-reference the API pages generated from `src/`.

---

## Governing equation

\f[
\alpha \frac{\partial\phi}{\partial t}
+ \nabla\cdot(\mathbf{u}\,\phi)
+ \nabla\cdot(-\mathcal{D}\nabla\phi)
+ \beta\,\phi + \gamma = 0
\f]

| Term | API |
|------|-----|
| Transient | `transientTerm` |
| Convection | `convectionTerm`, `convectionUpwindTerm`, `convectionTvdTerm` |
| Diffusion | `diffusionTerm` + `harmonicMean` |
| Linear / constant source | `linearSourceTerm`, `constantSourceTerm` |
| Boundaries | `boundaryCondition` |
| Solve | `solvePDE`, `solveExplicitPDE` |

---

## Table of contents

### Part I — Theory and concepts

1. @ref fv_fundamentals — control volumes, conservation, semi-discrete form
2. @ref mesh_and_indexing — `MeshStructure`, ghost cells, \(G(i,j)\) indexing
3. @ref mesh_types — geometry dimension tags (`eCartesian_2D`, …)
4. @ref fields — `CellVariable`, `FaceVariable`, harmonic mean
5. @ref boundary_conditions — Robin form \(A\partial_n\phi + B\phi = C\)

### Part II — Discretization and solution

6. @ref discretization_operators — stencil formulas for each term
7. @ref sparse_assembly — triplet pattern used in all `src/` modules
8. @ref solvers_and_pipeline — end-to-end workflow and examples

### Part III — Practice

9. @ref tutorial_diffusion — minimal 1D diffusion walkthrough
10. @ref visualization — VTK XML output and ParaView

### Part IV — Source code map

| Directory | Role | Doxygen group |
|-----------|------|---------------|
| `src/cfvtool.h`, `cfvtool.cpp` | Mesh + BC API | @ref cfvtool_mesh, @ref cfvtool_boundary |
| `src/CFVTool_global.h` | Dimension constants | @ref cfvtool_core |
| `src/fields/` | Field variables | @ref cfvtool_fields |
| `src/boundary/` | BC matrix assembly | @ref cfvtool_boundary |
| `src/discretization/` | PDE operators | @ref cfvtool_discretization |
| `src/solvers/` | Linear solve | @ref cfvtool_solvers |
| `src/visualization/` | VTU writer | @ref cfvtool_visualization |
| `src/internal/` | Indexing + triplets | (internal helpers) |

See also @ref code_map for file-to-concept mapping.

---

## Quick start

```cpp
#include "cfvtool.h"
using namespace CFVTool;

auto m  = createMesh1D(20, 50.0);
auto BC = createBC(m.MS);
BC.Left.B(0,0)  = 1; BC.Left.C(0,0)  = 1;
BC.Right.B(0,0) = 1; BC.Right.C(0,0) = 0;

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

Examples live in `Examples/`; MATLAB reference code in `matlab/` (maintainer gold files).
