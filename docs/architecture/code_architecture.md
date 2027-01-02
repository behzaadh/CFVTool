# Inside CFVTool: Code Architecture & Design

:::{admonition} Learning Objectives
:class: tip
- Navigate every folder and header inside `src/` and understand how it maps to FVM theory.
- Understand CFVTool's **five core C++17 engineering pillars**: compile-time coordinate dispatch (`StaticGeometry`), $O(N)$ direct CSC assembly (`stencilMatrix`), ghost-cell unification, additive sparse operators, and multi-language bindings.
:::

## Layered Software Architecture

CFVTool is deliberately designed so that **students can read the C++ source code alongside their FVM textbook**—there is no opaque framework magic. Every mathematical concept lives in one clean, focused module:

:::{figure} ../figures/fig_21_cfvtool_architecture.png
:name: fig-cfvtool-arch
:width: 100%

**Layered C++17 architecture of CFVTool:** Public user code (C++, Python, MATLAB, or Julia) calls modular FVM operators backed by zero-overhead compile-time coordinate metrics (`StaticGeometry`) and $O(N)$ direct sparse matrix assembly (`stencilMatrix`), feeding Eigen 5.0 / OpenMP / Intel oneMKL linear solvers.
:::

## Source File Map (`src/`)

| File / Folder | Mathematical Concept | Key Symbols |
|---|---|---|
| `src/CFVTool_global.h` | Coordinate system tags | `eCartesian_1D`, `eRadial_2D`, `eSpherical_3D`, `dimIs()` |
| `src/cfvtool.h`, `src/cfvtool.cpp` | Structured mesh constructors & BC structs | `MeshStructure`, `createMesh*`, `BoundaryCondition`, `sBC` |
| `src/fields/FieldVariables.hpp/.cpp` | Cell & face variables, ghost padding, face averages | `CellVariable`, `FaceVariable`, `harmonicMean`, `tvdMean`, `fluxLimiter`, `cellVolume`, `domainInt` |
| `src/fields/FieldOperations.hpp` | Elementwise math on fields (like MATLAB `.*`, `./`) | `+`, `-`, `*`, `/`, `pow`, `sqrt`, `celleval`, `funceval` |
| `src/boundary/BoundaryCondition.cpp` | Ghost-row BC matrix assembly & corner scaling | `createBC`, `boundaryCondition` |
| `src/discretization/Discretization.hpp/.cpp` | FVM spatial & temporal PDE operators | `diffusionTerm`, `convectionTerm`, `convectionUpwindTerm`, `convectionTvdTerm`, `transientTerm`, `linearSourceTerm`, `constantSourceTerm`, `gradientTerm`, `divergenceTerm` |
| `src/discretization/RhieChow.hpp/.cpp` | Collocated pressure–velocity coupling | `RhieChow` |
| `src/solvers/SolvePDE.hpp/.cpp` | Equilibrated direct/iterative solve & factorization cache | `solveLinearSystem`, `solvePDE`, `PDESolver`, `solveExplicitPDE` |
| `src/solvers/BlockSystem.hpp/.cpp` | Monolithic coupled PDE block assembly | `blockMatrix`, `blockVector`, `splitCells`, `solveBlockPDE` |
| `src/solvers/MklSolvers.cpp` | Optional multi-threaded PARDISO & FGMRES | Built when `CFVTOOL_ENABLE_MKL=ON` |
| `src/physics/` | Reservoir rock/fluid properties & steam tables | `krw`, `kro`, `pc_drain`, `field2d`, `SteamTables`, `FluidProperties` |
| `src/visualization/` | Zero-dependency VTK XML writer & optional Qt Graphs | `exportVtu`, `VtuWriter`, `showScalarFieldQt` |
| `src/internal/` | Zero-overhead coordinate metrics & direct CSC assembly | `GridGeometry`, `StaticGeometry`, `withGeometry`, `stencilMatrix`, `tvdCorrection` |

## The 5 Engineering Pillars of CFVTool

### 1. One Operator, Nine Coordinate Systems (`StaticGeometry`)
In naive FVM codes, `diffusionTerm` is copy-pasted nine times—once for 1D Cartesian, once for 2D Cartesian, once for Cylindrical, once for Spherical, etc.

In CFVTool (`src/internal/GridGeometry.hpp`), `diffusionTerm` is written **once in 6 lines**:

```cpp
SpMat diffusionTerm(const FaceVariable &D)
{
    return assembleFluxOperator(D, [](const AxisStencil &s, double Dlo, double Dhi) {
        const double lo = s.areaLo * Dlo / (s.scale * 0.5 * (s.wLo + s.wP));
        const double hi = s.areaHi * Dhi / (s.scale * 0.5 * (s.wP + s.wHi));
        return Coefficients{lo, -(lo + hi), hi};
    });
}
```

How does it stay fast? `withGeometry(mesh, ...)` inspects `mesh.Dimension` **once**, then instantiates `StaticGeometry<Metric<Rank, Radial, Angular>>`. Inside the cell loop, `if constexpr` eliminates unused axes and coordinate branches at **compile time**!

### 2. $O(N)$ Direct CSC Matrix Construction (`stencilMatrix`)
A classic beginner mistake in Eigen is calling `M.coeffRef(row, col) = val` inside a loop over 100,000 cells—causing repeated memory reallocations ($O(N^2)$ slowness!).

CFVTool's `internal::stencilMatrix` (`src/internal/SparseAssembly.hpp`) knows at compile time that each interior cell has fixed column offsets (`-stride`, `0`, `+stride`), so it constructs Eigen's compressed sparse column (CSC) arrays directly in **two linear passes without sorting**! Irregular patterns (`boundaryCondition` and `blockMatrix`) use reserved `std::vector<Eigen::Triplet<double>>` followed by a single `setFromTriplets()`.

### 3. Unified Ghost Cells Keep Interior Stencils Branch-Free
Every interior cell `i = 1..Nx` applies the exact same stencil formula—even cells touching the domain boundary! Boundary physics lives exclusively in the disjoint ghost rows produced by `boundaryCondition(BC)`, which makes adding operators (`M = Mconv - Mdiff + Mt + Mbc`) algebraically clean.

### 4. Equilibrated Linear Solvers & Cached Factorizations (`PDESolver`)
Before solving $\mathbf{M}\boldsymbol{\phi} = \mathbf{b}$, `solveLinearSystem` scales rows and columns so the largest entry is $1$. In transient loops, `PDESolver` tracks the sparsity pattern and values:
- **Identical matrix:** reuses the complete LU factorization (skipping both analysis and factorization!).
- **Same sparsity pattern, new values:** MKL PARDISO skips symbolic analysis automatically (2× faster on nonlinear problems like `acidizing_core_flood.cpp`!).

### 5. True Cross-Language Consistency
The Python (`pybind11`), MATLAB (`MEX`), and Julia (`C` ABI) wrappers all call the exact same C++17 library with identical function names, letting students prototype in Python or MATLAB and deploy in compiled C++ seamlessly.
