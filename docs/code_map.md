# Source code map

This page ties each file under `src/` to the finite-volume concepts in the book chapters.

## Header index

| File | Doxygen group | Chapter |
|------|---------------|---------|
| `CFVTool_global.h` | [cfvtool_core](../src/CFVTool_global.h) | [Mesh geometry tags](mesh_types.md) |
| `cfvtool.h` | [cfvtool_mesh](../src/cfvtool.h), [cfvtool_boundary](../src/cfvtool.h) | [Mesh and Indexing](mesh_and_indexing.md), [Boundary Conditions](boundary_conditions.md) |
| `fields/FieldVariables.hpp` | [cfvtool_fields](../src/fields/FieldVariables.hpp) | [Field Variables and Averaging](fields.md) |
| `fields/FieldOperations.hpp` | [cfvtool_field_operations](../src/fields/FieldOperations.hpp) | [Field Variables and Averaging](fields.md) |
| `discretization/Discretization.hpp` | [cfvtool_discretization](../src/discretization/Discretization.hpp) | [Discretization Operators](discretization_operators.md) |
| `discretization/RhieChow.hpp` | [cfvtool_discretization](../src/discretization/Discretization.hpp) | [Discretization Operators](discretization_operators.md) |
| `solvers/SolvePDE.hpp` | [cfvtool_solvers](../src/solvers/SolvePDE.hpp) | [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) |
| `solvers/SolverOptions.hpp` | [cfvtool_solvers](../src/solvers/SolvePDE.hpp) | [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) |
| `solvers/BlockSystem.hpp` | [cfvtool_solvers](../src/solvers/SolvePDE.hpp) | [Solvers and End-to-End Pipeline](solvers_and_pipeline.md) |
| `physics/TwoPhaseFlow.hpp` | [cfvtool_two_phase](../src/physics/TwoPhaseFlow.hpp) | — |
| `physics/RandomField.hpp` | [cfvtool_random_field](../src/physics/RandomField.hpp) | — |
| `physics/SteamTables.hpp` (optional) | [cfvtool_steam_tables](../src/physics/SteamTables.hpp) | — |
| `physics/FluidProperties.hpp` (optional) | [cfvtool_fluid_properties](../src/physics/FluidProperties.hpp) | — |
| `visualization/VtuWriter.hpp` | [cfvtool_visualization](../src/visualization/VtuWriter.hpp) | [Visualization with VTK XML](visualization.md) |
| `internal/GridIndex.hpp` | — | [Mesh and Indexing](mesh_and_indexing.md) |
| `internal/GridGeometry.hpp` | — | [Discretization Operators](discretization_operators.md) |
| `internal/PowerSum.hpp` (optional) | — | — |
| `internal/SparseAssembly.hpp` | — | [Sparse Matrix Assembly](sparse_assembly.md) |

## Implementation files

| File | What it implements |
|------|-------------------|
| `cfvtool.cpp` | All `createMesh*` constructors |
| `boundary/BoundaryCondition.cpp` | `createBC*`, `boundaryCondition*` sparse assembly |
| `fields/FieldVariables.cpp` | `createCellVariable`, `harmonicMean`, `cellBoundary*` |
| `discretization/Discretization.cpp` | All `*Term` operators and flux limiters |
| `discretization/RhieChow.cpp` | `RhieChow` face velocities |
| `solvers/SolvePDE.cpp` | `solveLinearSystem`, `solvePDE`, `PDESolver`, `solveExplicitPDE` |
| `solvers/MklSolvers.cpp` | PARDISO and FGMRES of Intel oneMKL |
| `solvers/MklLibrary.cpp` | Searches and loads oneMKL when the program runs |
| `solvers/BlockSystem.cpp` | `blockMatrix`, `blockVector`, `splitCells`, `solveBlockPDE` |
| `physics/TwoPhaseFlow.cpp` | Corey relative permeability, Brooks-Corey capillary pressure |
| `physics/RandomField.cpp` | `field2d` random permeability |
| `physics/SteamTables.cpp` | IAPWS-IF97 water and steam; coefficients in `internal/IF97Coefficients.hpp` |
| `physics/FluidProperties.cpp` | CO2, CO2-brine and nitrogen |
| `visualization/VtuWriter.cpp` | VTK XML streaming writer |

`SteamTables` and `FluidProperties` are built only with `-DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON`.

## Other folders

| Folder | Content |
|--------|---------|
| `interfaces/python` | Python module `cfvtool4py` (pybind11), with an example and tests |
| `interfaces/matlab` | MATLAB package `cfvtool` (MEX), with an example and tests |
| `interfaces/julia` | Julia package `CFVTool`, which calls a small C library, with an example and tests |
| `profiling` | Times of the linear solvers in a complete simulation |

The README in [interfaces](https://github.com/behzaadh/CFVTool/tree/main/interfaces) explains how to build and use the interfaces.

## Data flow through `src/`

```
cfvtool.cpp          MeshStructure  (geometry, metrics)
        |
        +--> FieldVariables.cpp   CellVariable, FaceVariable
        |
        +--> BoundaryCondition.cpp  (M_bc, b_bc)
        |
        +--> Discretization.cpp     M_diff, M_conv, M_trans, …
        |
        +--> SolvePDE.cpp           phi = M \ b
        |
        +--> VtuWriter.cpp          ParaView output
```

## Key design choices

1. **Ghost cells** — One layer around the domain; same size as interior stencil width.
2. **Face staggering** — `FaceVariable` holds $D_f$, $u_f$; `CellVariable` holds $\phi_P$.
3. **Additive assembly** — Operators are sparse matrices summed with Eigen `operator+`.
4. **Direct and triplet build** — No per-coefficient `coeffRef` in loops ([Sparse Matrix Assembly](sparse_assembly.md)).
5. **Geometry dispatch** — `withGeometry` tests `Dimension` once per operator. The loops inside are compiled separately for each coordinate system, without tests of geometry or axis.

## MATLAB correspondence

| MATLAB folder | C++ location |
|---------------|--------------|
| `matlab/MeshGeneration/` | `cfvtool.cpp` |
| `matlab/Boundary/` | `boundary/BoundaryCondition.cpp` |
| `matlab/MeshGeneration/createCellVariable.m` | `fields/FieldVariables.cpp` |
| `matlab/Utilities/harmonicMean.m` | `harmonicMean` in same file |
| `matlab/Discretization/` | `discretization/Discretization.cpp` |
| `matlab/Solvers/solvePDE.m` | `solvers/SolvePDE.cpp` |
| `matlab/Classes/` operators, `funceval.m`, `celleval.m` | `fields/FieldOperations.hpp` |
| `matlab/Utilities/domainInt.m`, `cellVolume.m` | `fields/FieldVariables.cpp` |
| `matlab/Utilities/RhieChow.m` | `discretization/RhieChow.cpp` |
| `matlab/Utilities/reshapeCell.m`, `[A B; C D]` | `solvers/BlockSystem.cpp` |
| `matlab/FieldGeology/` (kr, pc) | `physics/TwoPhaseFlow.cpp` |
| `matlab/FieldGeology/field2d.m` | `physics/RandomField.cpp` |
| `matlab/PhysicalProperties/IAPWS_IF97.m` | `physics/SteamTables.cpp` |
| `matlab/PhysicalProperties/` (other files) | `physics/FluidProperties.cpp` |
| `matlab/Visualization/` | `visualization/VtuWriter.cpp` |

Gold matrices in `Tests/*.mtx` validate numerical agreement with MATLAB.
