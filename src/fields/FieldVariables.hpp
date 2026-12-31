/**
 * @file FieldVariables.hpp
 * @brief Cell-centered and face-centered fields, ghost padding, and face averaging.
 *
 * @details
 * Finite-volume fluxes need values at **faces**; primary unknowns live at **cell centers**.
 * This module bridges the two representations.
 *
 * Theory: @ref fields.
 *
 * @see harmonicMean, createCellVariable, cellBoundary
 */

#ifndef CFVTOOL_FIELDS_H
#define CFVTOOL_FIELDS_H

#include "cfvtool.h"
#include <functional>
#include <string>

namespace CFVTool {

/**
 * @defgroup cfvtool_fields Field variables
 * @brief Storage for \(\phi\) at cells and \(D, u\) at faces.
 * @{
 */

/**
 * @brief Scalar field stored at cell centers (including ghost layer).
 *
 * `Value` layout:
 * - 1D: \((N_x+2)\times 1\)
 * - 2D: \((N_x+2)\times(N_y+2)\)
 * - 3D: flattened \((N_x+2)(N_y+2)(N_z+2)\times 1\)
 */
struct CellVariable
{
    CellVariable() = default;
    CellVariable(const MeshStructure& domain, const MatrixXd& value);

    MeshStructure Domain;
    MatrixXd      Value; ///< \(\phi_P\) at each cell index
};

/**
 * @brief Tensor components on staggered faces for flux evaluation.
 *
 * | Member | Staggering (2D) | Flux direction |
 * |--------|-----------------|----------------|
 * | `Xvalue` | \((N_x+1)\times N_y\) (2D) or \((N_x+1)\times N_y N_z\) (3D) | \(x\) (east/west) |
 * | `Yvalue` | \(N_x\times(N_y+1)\) (2D) or \(N_x\times(N_y+1)N_z\) (3D) | \(y\) (north/south) |
 * | `Zvalue` | 3D: \(N_x\times N_y(N_z+1)\) | \(z\) |
 */
struct FaceVariable
{
    FaceVariable() = default;
    FaceVariable(const MeshStructure& domain,
                 const MatrixXd&      xvalue,
                 const MatrixXd&      yvalue = MatrixXd(),
                 const MatrixXd&      zvalue = MatrixXd());

    MeshStructure Domain;
    MatrixXd      Xvalue;
    MatrixXd      Yvalue;
    MatrixXd      Zvalue;
};

/** @brief Vector field \f$(\phi_x,\phi_y,\phi_z)\) at cell centers. */
struct CellVector
{
    CellVector() = default;
    CellVector(const MeshStructure& domain,
               const MatrixXd&      xvalue,
               const MatrixXd&      yvalue = MatrixXd(),
               const MatrixXd&      zvalue = MatrixXd());

    MeshStructure Domain;
    MatrixXd      Xvalue;
    MatrixXd      Yvalue;
    MatrixXd      Zvalue;
};

/**
 * @brief Compute ghost layer for 1D from Robin BC.
 *
 * Solves \(A(\phi_1-\phi_0)/\Delta x + B(\phi_0+\phi_1)/2 = C\) for \(\phi_0\).
 */
MatrixXd cellBoundary1D(const MatrixXd& phi, const BoundaryCondition& BC);
/** @brief 2D ghost padding (interior copied; ghosts filled in solve pipeline). */
MatrixXd cellBoundary2D(const MatrixXd& phi, const BoundaryCondition& BC);
/** @brief 3D ghost padding with `lin3D` ordering. */
MatrixXd cellBoundary3D(const MatrixXd& phi, const BoundaryCondition& BC);
/** @brief Polar \((r,\theta)\) ghost layout. */
MatrixXd cellBoundaryRadial2D(const MatrixXd& phi, const BoundaryCondition& BC);
/** @brief Dispatch by `BC.Domain.Dimension`. */
MatrixXd cellBoundary(const MatrixXd& phi, const BoundaryCondition& BC);

/**
 * @brief Create a cell field with optional BC-based ghost fill.
 * @param mesh Target grid.
 * @param cellval Interior values (scalar, matrix, or full padded array).
 * @param BC If non-null, used for `cellBoundary`; else `createBC(mesh)`.
 */
CellVariable createCellVariable(const MeshStructure&          mesh,
                                const MatrixXd&               cellval,
                                const BoundaryCondition*      BC = nullptr);
/** @overload Scalar constant initializer. */
CellVariable createCellVariable(const MeshStructure&     mesh,
                                double                   cellval,
                                const BoundaryCondition* BC = nullptr);

/** @brief Uniform face field (velocity or diffusivity) for all faces. */
FaceVariable createFaceVariable(const MeshStructure& mesh, double val);
/** @brief Uniform cell vector field. */
CellVector   createCellVector(const MeshStructure& mesh, double x, double y = 0, double z = 0);

/** @brief Flux-limiter function type \f$\psi(r)\f$ used by TVD schemes. */
using FluxLimiter = std::function<double(double)>;

/**
 * @brief Return a flux-limiter functor by name.
 * @param name `SUPERBEE` (default), `MinMod`, `VanLeer`, `VanAlbada1/2`,
 *             `MUSCL`, `Koren`, `QUICK`, `UMIST`, `CHARM`, `HCUS`, `HQUICK`, `Osher`, `Sweby`.
 */
FluxLimiter fluxLimiter(const std::string& name = "SUPERBEE");

/**
 * @brief Harmonic average of cell \(\mathcal{D}\) onto faces.
 *
 * \f[
 * D_f = \frac{D_P D_E(\Delta x_P+\Delta x_E)}{D_E\Delta x_P + D_P\Delta x_E}
 * \f]
 *
 * Used by `diffusionTerm` for variable diffusivity.
 */
FaceVariable harmonicMean(const CellVariable& phi);

/** @brief Arithmetic (cell-size weighted) face average. */
FaceVariable arithmeticMean(const CellVariable& phi);

/** @brief Geometric face average (positive fields only). */
FaceVariable geometricMean(const CellVariable& phi);

/** @brief Linear (distance weighted) face interpolation. */
FaceVariable linearMean(const CellVariable& phi);

/**
 * @brief Upwind face value of \(\phi\) for convection (uses flow direction in \p u).
 * @see convectionUpwindTerm
 */
FaceVariable upwindMean(const CellVariable& phi, const FaceVariable& u);

/**
 * @brief TVD-limited face reconstruction for `convectionTvdTerm`.
 * @param limiter `"SUPERBEE"`, `"MinMod"`, `"VanLeer"`, …
 */
FaceVariable tvdMean(const CellVariable& phi, const FaceVariable& u, const std::string& limiter = "SUPERBEE");

/** @brief Extract interior cells without ghost layer. */
MatrixXd interiorValues(const CellVariable& phi);

/** @} */ // cfvtool_fields

} // namespace CFVTool

#endif // CFVTOOL_FIELDS_H
