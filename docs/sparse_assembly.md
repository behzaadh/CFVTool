# Sparse Matrix Assembly

CFVTool builds every operator as an `Eigen::SparseMatrix<double>` (`SpMat`). Internal helpers live in `src/internal/SparseAssembly.hpp`.

There are two ways to build a matrix:

- **`stencilMatrix`** for the operators (diffusion, convection, transient and source terms). Every row has the same known pattern.
- **Triplets** for boundary conditions and block systems, where the pattern is irregular.

## stencilMatrix

An operator in $d$ dimensions couples a cell to its $2d$ neighbours, so each interior row has $2d+1$ entries at fixed distances from the diagonal. Both are known from the mesh type at compile time. `stencilMatrix` uses this to write the compressed matrix without sorting:

1. Compute the $2d+1$ coefficients of every cell and count the entries per column.
2. Turn the counts into column start positions.
3. Write each coefficient to its final place.

Exact zeros are left out, as with triplets.

## Why triplets?

Random insertion with `M.coeffRef(i,j) = v` reallocates frequently and is $O(N^2)$ on large grids. The standard pattern:

1. `std::vector<Eigen::Triplet<double>> triplets`
2. `triplets.reserve(estimate)` — typically 5–7 per interior cell
3. `addTriplet(triplets, row, col, value)` for each stencil link
4. `fromTriplets(nRows, nCols, triplets)` → single `setFromTriplets`

Duplicate $(i,j)$ entries are **summed** by Eigen.

## addTriplet

Skips exact zeros to keep `nnz` small:

```cpp
inline void addTriplet(std::vector<Eigen::Triplet<double>>& t,
                       Eigen::Index row, Eigen::Index col, double value)
{
    if (value != 0.0) t.emplace_back(static_cast<int>(row), static_cast<int>(col), value);
}
```

## fromTriplets

```cpp
SpMat M(rows, cols);
M.setFromTriplets(triplets.begin(), triplets.end());
M.makeCompressed();
```

## Indexing helpers

`GridIndex.hpp`:

| Function | Formula |
|----------|---------|
| `lin2D(i,j,Nx)` | $i + j(N_x+2)$ |
| `lin3D(i,j,k,Nx,Ny)` | $i + j(N_x+2) + k(N_x+2)(N_y+2)$ |

Row/column indices in triplets match `CellVariable::Value` layout.

## Operator sizing

| Geometry | Matrix size |
|----------|-------------|
| 1D | $(N_x+2)\times(N_x+2)$ |
| 2D | $(N_x+2)(N_y+2)$ square |
| 3D | $(N_x+2)(N_y+2)(N_z+2)$ square |

## Adding operators

Eigen sparse `operator+` preserves sparsity pattern union. For tutorial sizes this is inexpensive. Production code may pre-sum triplets in one pass.

## Gold-file verification

MATLAB exports operators with `savemtx`; tests load with `Eigen::loadMarket` and compare `norm(M_cpp - M_mat, inf) < 1e-12`.

Regenerate references: `matlab/Tests/export_gold_data.m`.
