/**
 * @file SparseAssembly.hpp
 * @brief Triplet-based sparse matrix assembly helpers.
 *
 * @details
 * All FV operators batch `(row, col, value)` triplets then call `setFromTriplets`
 * once. This is \f$O(N)\f$ in memory and time for structured stencils.
 *
 * Guide: @ref sparse_assembly.
 */

#ifndef CFVTOOL_SPARSE_ASSEMBLY_H
#define CFVTOOL_SPARSE_ASSEMBLY_H

#include <vector>
#include <Eigen/Sparse>

namespace CFVTool
{
    namespace internal
    {

        using SpMat = Eigen::SparseMatrix<double>;

        /**
         * @brief Build compressed `SpMat` from triplet list (duplicate indices summed).
         */
        inline SpMat fromTriplets(int rows, int cols,
                                  const std::vector<Eigen::Triplet<double>> &triplets)
        {
            SpMat M(rows, cols);
            M.setFromTriplets(triplets.begin(), triplets.end());
            M.makeCompressed();
            return M;
        }

        /**
         * @brief Append one stencil coefficient; skips exact zero.
         */
        inline void addTriplet(std::vector<Eigen::Triplet<double>> &t,
                               int row, int col, double value)
        {
            if (value != 0.0)
            {
                t.emplace_back(row, col, value);
            }
        }

    } // namespace internal
} // namespace CFVTool

#endif
