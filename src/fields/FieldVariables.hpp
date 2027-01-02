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

// Before the guard on purpose: cfvtool.h includes this header, and the module headers after
// it need the field types. This makes every module header usable as the first include.
#include "cfvtool.h"

#ifndef CFVTOOL_FIELDS_H
#define CFVTOOL_FIELDS_H

#include <functional>
#include <string>

namespace CFVTool
{

    /**
     * @defgroup cfvtool_fields Field variables
     * @brief Storage for \f$\phi\f$ at cells and \f$D, u\f$ at faces.
     * @{
     */

    /**
     * @brief Scalar field stored at cell centers (including ghost layer).
     *
     * `Value` layout:
     * - 1D: \f$(N_x+2)\times 1\f$
     * - 2D: \f$(N_x+2)\times(N_y+2)\f$
     * - 3D: flattened \f$(N_x+2)(N_y+2)(N_z+2)\times 1\f$
     */
    struct CellVariable
    {
        CellVariable() = default;
        CellVariable(const MeshStructure &domain, const MatrixXd &value);

        MeshStructure Domain;
        MatrixXd Value; ///< \f$\phi_P\f$ at each cell index
    };

    /**
     * @brief Tensor components on staggered faces for flux evaluation.
     *
     * | Member | Staggering (2D) | Flux direction |
     * |--------|-----------------|----------------|
     * | `Xvalue` | \f$(N_x+1)\times N_y\f$ (2D) or \f$(N_x+1)\times N_y N_z\f$ (3D) | \f$x\f$ (east/west) |
     * | `Yvalue` | \f$N_x\times(N_y+1)\f$ (2D) or \f$N_x\times(N_y+1)N_z\f$ (3D) | \f$y\f$ (north/south) |
     * | `Zvalue` | 3D: \f$N_x\times N_y(N_z+1)\f$ | \f$z\f$ |
     */
    struct FaceVariable
    {
        FaceVariable() = default;
        FaceVariable(const MeshStructure &domain,
                     const MatrixXd &xvalue,
                     const MatrixXd &yvalue = MatrixXd(),
                     const MatrixXd &zvalue = MatrixXd());

        MeshStructure Domain;
        MatrixXd Xvalue;
        MatrixXd Yvalue;
        MatrixXd Zvalue;
    };

    /** @brief Vector field \f$(\phi_x,\phi_y,\phi_z)\f$ at cell centers. */
    struct CellVector
    {
        CellVector() = default;
        CellVector(const MeshStructure &domain,
                   const MatrixXd &xvalue,
                   const MatrixXd &yvalue = MatrixXd(),
                   const MatrixXd &zvalue = MatrixXd());

        MeshStructure Domain;
        MatrixXd Xvalue;
        MatrixXd Yvalue;
        MatrixXd Zvalue;
    };

    /**
     * @brief Pad interior values with ghost cells that satisfy the boundary conditions.
     *
     * Each ghost value solves the same relation that `boundaryCondition` assembles, e.g. at the
     * left boundary \f$A(\phi_1-\phi_0)/\Delta x + B(\phi_0+\phi_1)/2 = C\f$. For angular directions
     * the cell width is an arc length. Periodic boundaries copy the opposite interior cell.
     * Works for every geometry; corner and edge ghosts are zero because no operator reads them.
     */
    MatrixXd cellBoundary(const MatrixXd &phi, const BoundaryCondition &BC);

    /** @name Per-geometry names
     * Kept for source compatibility. The geometry is always taken from the mesh.
     * @{ */
    inline MatrixXd cellBoundary1D(const MatrixXd &phi, const BoundaryCondition &BC) { return cellBoundary(phi, BC); }
    inline MatrixXd cellBoundary2D(const MatrixXd &phi, const BoundaryCondition &BC) { return cellBoundary(phi, BC); }
    inline MatrixXd cellBoundary3D(const MatrixXd &phi, const BoundaryCondition &BC) { return cellBoundary(phi, BC); }
    inline MatrixXd cellBoundaryRadial2D(const MatrixXd &phi, const BoundaryCondition &BC) { return cellBoundary(phi, BC); }
    /** @} */

    /**
     * @brief Create a cell field with optional BC-based ghost fill.
     * @param mesh Target grid.
     * @param cellval Interior values (scalar, matrix, or full padded array). Throws
     *                `std::invalid_argument` if the size does not match the mesh.
     * @param BC If non-null, used for `cellBoundary`; else `createBC(mesh)`.
     */
    CellVariable createCellVariable(const MeshStructure &mesh,
                                    const MatrixXd &cellval,
                                    const BoundaryCondition *BC = nullptr);
    /** @overload Scalar constant initializer. */
    CellVariable createCellVariable(const MeshStructure &mesh,
                                    double cellval,
                                    const BoundaryCondition *BC = nullptr);

    /** @brief Uniform face field (velocity or diffusivity) for all faces. */
    FaceVariable createFaceVariable(const MeshStructure &mesh, double val);
    /** @brief Uniform cell vector field. */
    CellVector createCellVector(const MeshStructure &mesh, double x, double y = 0, double z = 0);

    /** @brief Flux-limiter function type \f$\psi(r)\f$ used by TVD schemes. */
    using FluxLimiter = std::function<double(double)>;

    /**
     * @brief Return a flux-limiter functor by name.
     * @param name `SUPERBEE` (default), `MinMod`, `VanLeer`, `VanAlbada1/2`,
     *             `MUSCL`, `Koren`, `QUICK`, `UMIST`, `CHARM`, `HCUS`, `HQUICK`, `Osher`, `Sweby`,
     *             `ospre`, `smart`. Upper and lower case are the same. Throws
     *             `std::invalid_argument` for other names.
     *
     * The argument of the limiter is \f$r = (\phi_P - \phi_W) / (\phi_E - \phi_P)\f$ for flow from W to E, and
     * the face value is \f$\phi_P + \frac{1}{2}\psi(r)(\phi_E - \phi_P)\f$. `CHARM`, `HCUS`, `HQUICK`, `Koren`
     * and `smart` differ from MATLAB FVTool, which uses their formulas for \f$1/r\f$.
     */
    FluxLimiter fluxLimiter(const std::string &name = "SUPERBEE");

    /**
     * @brief Harmonic average of cell \f$\mathcal{D}\f$ onto faces.
     *
     * \f[
     * D_f = \frac{D_P D_E(\Delta x_P+\Delta x_E)}{D_E\Delta x_P + D_P\Delta x_E}
     * \f]
     *
     * Used by `diffusionTerm` for variable diffusivity.
     */
    FaceVariable harmonicMean(const CellVariable &phi);

    /** @brief Arithmetic (cell-size weighted) face average. */
    FaceVariable arithmeticMean(const CellVariable &phi);

    /** @brief Geometric face average (positive fields only). */
    FaceVariable geometricMean(const CellVariable &phi);

    /** @brief Linear (distance weighted) face interpolation. */
    FaceVariable linearMean(const CellVariable &phi);

    /**
     * @brief Upwind face value of \f$\phi\f$ for convection (uses flow direction in \p u).
     * @see convectionUpwindTerm
     */
    FaceVariable upwindMean(const CellVariable &phi, const FaceVariable &u);

    /**
     * @brief TVD-limited face reconstruction, consistent with `convectionTvdTerm`.
     * @param limiter `"SUPERBEE"`, `"MinMod"`, `"VanLeer"`, …
     */
    FaceVariable tvdMean(const CellVariable &phi, const FaceVariable &u, const std::string &limiter = "SUPERBEE");

    /** @brief Extract interior cells without ghost layer. */
    MatrixXd interiorValues(const CellVariable &phi);

    /** @brief Volume of every cell, with zero-gradient ghosts. See `StaticGeometry::volume`. */
    CellVariable cellVolume(const MeshStructure &mesh);

    /** @brief Integral of a cell field over the domain (sum of value times cell volume). */
    double domainInt(const CellVariable &phi);

    /** @} */ // cfvtool_fields

} // namespace CFVTool

#endif // CFVTOOL_FIELDS_H
