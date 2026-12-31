/**
 * @file RhieChow.hpp
 * @brief Face velocities for pressure-velocity coupling on a collocated 2D grid.
 */

#ifndef CFVTOOL_RHIE_CHOW_H
#define CFVTOOL_RHIE_CHOW_H

#include "fields/FieldVariables.hpp"

namespace CFVTool {

/**
 * @ingroup cfvtool_discretization
 * @brief Rhie-Chow interpolation of cell velocities to faces.
 *
 * \f[
 * u_f = \overline{u}_f + \frac{V}{\overline{a_P}}
 *       \left(\overline{\frac{\partial p}{\partial x}} - \left.\frac{\partial p}{\partial x}\right|_f\right)
 * \f]
 *
 * The correction suppresses the checkerboard pressure that plain averaging allows.
 *
 * @param U,V Velocity components at cell centres.
 * @param U_aP,V_aP Diagonal coefficients of the two momentum equations.
 * @param P Pressure.
 * @param dPdx,dPdy Cell-centred pressure gradient, with ghost values.
 * @return Normal velocity on every face.
 *
 * As in MATLAB `RhieChow.m`, the velocity through the domain boundary is zero (closed
 * cavity), and the correction is left out in the cells along the walls parallel to the
 * velocity component. Cartesian 2D only; throws `std::invalid_argument` for other meshes.
 */
FaceVariable RhieChow(const CellVariable& U, const CellVariable& V,
                      const CellVariable& U_aP, const CellVariable& V_aP,
                      const CellVariable& P,
                      const CellVariable& dPdx, const CellVariable& dPdy);

} // namespace CFVTool

#endif // CFVTOOL_RHIE_CHOW_H
