/**
 * @file SparseAssembly.hpp
 * @brief Sparse matrix assembly helpers.
 *
 * @details
 * The FV operators fill their matrix directly with `stencilMatrix`, because the number of entries
 * per row is known at compile time. Boundary conditions and block systems batch
 * `(row, col, value)` triplets and then call `setFromTriplets` once. Both are \f$O(N)\f$.
 *
 * Guide: @ref sparse_assembly.
 */

#ifndef CFVTOOL_SPARSE_ASSEMBLY_H
#define CFVTOOL_SPARSE_ASSEMBLY_H

#include <algorithm>
#include <array>
#include <cstddef>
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

        /** @brief True if two compressed matrices have their entries at the same positions. */
        inline bool sameStructure(const SpMat &A, const SpMat &B)
        {
            return A.rows() == B.rows() && A.cols() == B.cols() && A.nonZeros() == B.nonZeros() &&
                   std::equal(A.outerIndexPtr(), A.outerIndexPtr() + A.outerSize() + 1, B.outerIndexPtr()) &&
                   std::equal(A.innerIndexPtr(), A.innerIndexPtr() + A.nonZeros(), B.innerIndexPtr());
        }

        /** @brief True if two compressed matrices have the same structure and exactly the same values. */
        inline bool sameMatrix(const SpMat &A, const SpMat &B)
        {
            return sameStructure(A, B) && std::equal(A.valuePtr(), A.valuePtr() + A.nonZeros(), B.valuePtr());
        }

        /**
         * @brief Append one stencil coefficient; skips exact zero.
         */
        inline void addTriplet(std::vector<Eigen::Triplet<double>> &t,
                               Eigen::Index row, Eigen::Index col, double value)
        {
            if (value != 0.0)
            {
                t.emplace_back(static_cast<int>(row), static_cast<int>(col), value);
            }
        }

        /**
         * @brief Square matrix with the same \p Points offsets from the diagonal in every interior row.
         *
         * The ghost rows are empty. Exact zeros are left out, as in `addTriplet`.
         *
         * @param g            `GridGeometry` or `StaticGeometry` of the mesh.
         * @param offsets      Column minus row of each point, in increasing order.
         * @param coefficients Called as `coefficients(i, j, k)`; returns `std::array<double, Points>`.
         */
        template <std::size_t Points, typename Geometry, typename F>
        SpMat stencilMatrix(const Geometry &g, const std::array<Eigen::Index, Points> &offsets, F coefficients)
        {
            const Eigen::Index size = g.paddedSize();
            SpMat M(size, size);

            // Count the entries of column c in start[c + 1]. The sums are then the column starts.
            std::vector<std::array<double, Points>> rows(static_cast<std::size_t>(g.interiorSize()));
            int *start = M.outerIndexPtr();
            auto values = rows.begin();
            g.forEachCell([&](int i, int j, int k)
                          {
                *values = coefficients(i, j, k);
                const Eigen::Index row = g.cell(i, j, k);
                for (std::size_t p = 0; p < Points; ++p) {
                    start[row + offsets[p] + 1] += (*values)[p] != 0.0;
                }
                ++values; });
            for (Eigen::Index c = 0; c < size; ++c)
            {
                start[c + 1] += start[c];
            }
            M.resizeNonZeros(start[size]);

            // Rows are visited in increasing order, so every column comes out sorted.
            std::vector<int> next(start, start + size);
            values = rows.begin();
            g.forEachCell([&](int i, int j, int k)
                          {
                const Eigen::Index row = g.cell(i, j, k);
                for (std::size_t p = 0; p < Points; ++p) {
                    if ((*values)[p] != 0.0) {
                        const int position = next[row + offsets[p]]++;
                        M.innerIndexPtr()[position] = static_cast<int>(row);
                        M.valuePtr()[position] = (*values)[p];
                    }
                }
                ++values; });
            return M;
        }

    } // namespace internal
} // namespace CFVTool

#endif
