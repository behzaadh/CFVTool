/**
 * @file BlockSystem.cpp
 * @brief Block matrix assembly for coupled equations.
 */

#include "solvers/BlockSystem.hpp"
#include "internal/GridGeometry.hpp"
#include "internal/SparseAssembly.hpp"
#include "solvers/SolvePDE.hpp"

#include <stdexcept>

namespace CFVTool
{
    namespace
    {

        using Eigen::Index;

        /** @brief Record the size of a block row or column, or check it against an earlier block. */
        void matchSize(Index &expected, Index actual)
        {
            if (expected == 0)
            {
                expected = actual;
            }
            else if (expected != actual)
            {
                throw std::invalid_argument("blockMatrix: block sizes do not match");
            }
        }

        /** @brief Turn sizes into starting positions and return the total. */
        Index toOffsets(std::vector<Index> &sizes)
        {
            Index total = 0;
            for (Index &size : sizes)
            {
                if (size == 0)
                {
                    throw std::invalid_argument("blockMatrix: a row or column has only empty blocks");
                }
                const Index start = total;
                total += size;
                size = start;
            }
            return total;
        }

    } // namespace

    SpMat blockMatrix(const std::vector<std::vector<SpMat>> &blocks)
    {
        if (blocks.empty() || blocks[0].empty())
        {
            throw std::invalid_argument("blockMatrix: no blocks given");
        }

        std::vector<Index> rows(blocks.size(), 0), cols(blocks[0].size(), 0);
        Index nonZeros = 0;
        for (std::size_t r = 0; r < blocks.size(); ++r)
        {
            if (blocks[r].size() != cols.size())
            {
                throw std::invalid_argument("blockMatrix: rows have different numbers of blocks");
            }
            for (std::size_t c = 0; c < cols.size(); ++c)
            {
                const SpMat &block = blocks[r][c];
                if (block.size() == 0)
                    continue;
                matchSize(rows[r], block.rows());
                matchSize(cols[c], block.cols());
                nonZeros += block.nonZeros();
            }
        }
        const Index totalRows = toOffsets(rows);
        const Index totalCols = toOffsets(cols);

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(nonZeros);
        for (std::size_t r = 0; r < blocks.size(); ++r)
        {
            for (std::size_t c = 0; c < cols.size(); ++c)
            {
                const SpMat &block = blocks[r][c];
                for (Index outer = 0; outer < block.outerSize(); ++outer)
                {
                    for (SpMat::InnerIterator it(block, outer); it; ++it)
                    {
                        triplets.emplace_back(static_cast<int>(rows[r] + it.row()),
                                              static_cast<int>(cols[c] + it.col()), it.value());
                    }
                }
            }
        }
        return internal::fromTriplets(static_cast<int>(totalRows), static_cast<int>(totalCols), triplets);
    }

    VectorXd blockVector(const std::vector<VectorXd> &parts)
    {
        Index total = 0;
        for (const VectorXd &part : parts)
            total += part.size();

        VectorXd result(total);
        Index start = 0;
        for (const VectorXd &part : parts)
        {
            result.segment(start, part.size()) = part;
            start += part.size();
        }
        return result;
    }

    std::vector<CellVariable> splitCells(const MeshStructure &mesh, const VectorXd &x)
    {
        const internal::GridGeometry g(mesh);
        const Index size = g.paddedSize();
        if (x.size() == 0 || x.size() % size != 0)
        {
            throw std::invalid_argument("splitCells: vector length is not a multiple of the mesh size");
        }

        std::vector<CellVariable> fields;
        for (Index start = 0; start < x.size(); start += size)
        {
            fields.emplace_back(mesh, MatrixXd::Map(x.data() + start, g.paddedRows(), g.paddedCols()));
        }
        return fields;
    }

    std::vector<CellVariable> solveBlockPDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS,
                                            const SolverOptions &options)
    {
        return PDESolver(options).solveBlockPDE(mesh, M, RHS);
    }

    std::vector<CellVariable> PDESolver::solveBlockPDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS)
    {
        return splitCells(mesh, solveLinearSystem(M, RHS));
    }

} // namespace CFVTool
