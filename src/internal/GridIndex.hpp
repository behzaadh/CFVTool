/**
 * @file GridIndex.hpp
 * @brief Linear index formulas for structured ghost-cell grids.
 *
 * @details
 * Maps multi-dimensional cell indices \f$(i,j,k)\f$ to the row/column index
 * used in `Eigen::SparseMatrix` assembly. Must match `CellVariable::Value`
 * storage order (column-major slices).
 *
 * @see mesh_and_indexing, lin2D, lin3D
 */

#ifndef CFVTOOL_GRID_INDEX_H
#define CFVTOOL_GRID_INDEX_H

#include <Eigen/Core>

namespace CFVTool
{
    namespace internal
    {

        using Eigen::Index;

        /**
         * @brief 2D linear index \f$G(i,j) = i + j\,(N_x+2)\f$.
         * @param i Column index \f$0\ldots N_x+1\f$.
         * @param j Row index \f$0\ldots N_y+1\f$.
         * @param nx Interior cell count \f$N_x\f$.
         */
        inline Index lin2D(Index i, Index j, Index nx)
        {
            return i + j * (nx + 2);
        }

        /**
         * @brief 3D linear index \f$G(i,j,k) = i + j(N_x+2) + k(N_x+2)(N_y+2)\f$.
         */
        inline Index lin3D(Index i, Index j, Index k, Index nx, Index ny)
        {
            return i + j * (nx + 2) + k * (nx + 2) * (ny + 2);
        }

    } // namespace internal
} // namespace CFVTool

#endif
