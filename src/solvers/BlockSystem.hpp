/**
 * @file BlockSystem.hpp
 * @brief Assembly and solution of several coupled equations on one mesh.
 *
 * @details
 * Two coupled unknowns, such as pressure and saturation, give a system
 *
 * \f[
 * \begin{bmatrix} M_{11} & M_{12} \\ M_{21} & M_{22} \end{bmatrix}
 * \begin{bmatrix} \phi_1 \\ \phi_2 \end{bmatrix} =
 * \begin{bmatrix} b_1 \\ b_2 \end{bmatrix}
 * \f]
 *
 * where each block is an ordinary operator matrix. MATLAB writes `[M11 M12; M21 M22]`.
 *
 * Workflow: @ref solvers_and_pipeline.
 */

#ifndef CFVTOOL_BLOCK_SYSTEM_H
#define CFVTOOL_BLOCK_SYSTEM_H

#include "fields/FieldVariables.hpp"
#include "solvers/SolverOptions.hpp"

#include <vector>

namespace CFVTool
{

    /**
     * @addtogroup cfvtool_solvers
     * @{
     */

    /**
     * @brief Join matrices into one, given as rows of blocks.
     *
     * A default-constructed `SpMat()` stands for a zero block; its size follows from the other
     * blocks in its row and column. Throws `std::invalid_argument` if the sizes do not fit.
     */
    SpMat blockMatrix(const std::vector<std::vector<SpMat>> &blocks);

    /** @brief Join right-hand sides into one vector. */
    VectorXd blockVector(const std::vector<VectorXd> &parts);

    /** @brief Split a solution vector into one cell field per unknown. */
    std::vector<CellVariable> splitCells(const MeshStructure &mesh, const VectorXd &x);

    /** @brief Solve a block system whose unknowns all live on \p mesh. */
    std::vector<CellVariable> solveBlockPDE(const MeshStructure &mesh, const SpMat &M, const VectorXd &RHS,
                                            const SolverOptions &options = {});

    /** @} */

} // namespace CFVTool

#endif // CFVTOOL_BLOCK_SYSTEM_H
