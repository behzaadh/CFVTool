# Source code map {#code_map}

This page ties each file under `src/` to the finite-volume concepts in the book chapters.

## Header index

| File | Doxygen group | Chapter |
|------|---------------|---------|
| `CFVTool_global.h` | @ref cfvtool_core | @ref mesh_types |
| `cfvtool.h` | @ref cfvtool_mesh, @ref cfvtool_boundary | @ref mesh_and_indexing, @ref boundary_conditions |
| `fields/FieldVariables.hpp` | @ref cfvtool_fields | @ref fields |
| `fields/FieldOperations.hpp` | @ref cfvtool_field_operations | @ref fields |
| `discretization/Discretization.hpp` | @ref cfvtool_discretization | @ref discretization_operators |
| `discretization/RhieChow.hpp` | @ref cfvtool_discretization | @ref discretization_operators |
| `solvers/SolvePDE.hpp` | @ref cfvtool_solvers | @ref solvers_and_pipeline |
| `solvers/BlockSystem.hpp` | @ref cfvtool_solvers | @ref solvers_and_pipeline |
| `physics/TwoPhaseFlow.hpp` | @ref cfvtool_two_phase | — |
| `physics/RandomField.hpp` | @ref cfvtool_random_field | — |
| `physics/SteamTables.hpp` (optional) | @ref cfvtool_steam_tables | — |
| `physics/FluidProperties.hpp` (optional) | @ref cfvtool_fluid_properties | — |
| `visualization/VtuWriter.hpp` | @ref cfvtool_visualization | @ref visualization |
| `internal/GridIndex.hpp` | — | @ref mesh_and_indexing |
| `internal/SparseAssembly.hpp` | — | @ref sparse_assembly |

## Implementation files

| File | What it implements |
|------|-------------------|
| `cfvtool.cpp` | All `createMesh*` constructors |
| `boundary/BoundaryCondition.cpp` | `createBC*`, `boundaryCondition*` sparse assembly |
| `fields/FieldVariables.cpp` | `createCellVariable`, `harmonicMean`, `cellBoundary*` |
| `discretization/Discretization.cpp` | All `*Term` operators and flux limiters |
| `discretization/RhieChow.cpp` | `RhieChow` face velocities |
| `solvers/SolvePDE.cpp` | `solveLinearSystem`, `solvePDE`, `solveExplicitPDE` |
| `solvers/BlockSystem.cpp` | `blockMatrix`, `blockVector`, `splitCells`, `solveBlockPDE` |
| `physics/TwoPhaseFlow.cpp` | Corey relative permeability, Brooks-Corey capillary pressure |
| `physics/RandomField.cpp` | `field2d` random permeability |
| `physics/SteamTables.cpp` | IAPWS-IF97 water and steam; coefficients in `internal/IF97Coefficients.hpp` |
| `physics/FluidProperties.cpp` | CO2, CO2-brine and nitrogen |
| `visualization/VtuWriter.cpp` | VTK XML streaming writer |

`SteamTables` and `FluidProperties` are built only with `-DCFVTOOL_ENABLE_FLUID_PROPERTIES=ON`.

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
2. **Face staggering** — `FaceVariable` holds \(D_f\), \(u_f\); `CellVariable` holds \(\phi_P\).
3. **Additive assembly** — Operators are sparse matrices summed with Eigen `operator+`.
4. **Triplet build** — No per-coefficient `coeffRef` in loops (@ref sparse_assembly).
5. **Geometry dispatch** — `Dimension` constant selects metric factors in diffusion/BC.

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
