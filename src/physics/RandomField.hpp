/**
 * @file RandomField.hpp
 * @brief Random, spatially correlated permeability fields.
 *
 * MATLAB: `matlab/FieldGeology/field2d.m`, after the surface generator of mysimlabs.com.
 */

#ifndef CFVTOOL_RANDOM_FIELD_H
#define CFVTOOL_RANDOM_FIELD_H

#include "cfvtool.h"

namespace CFVTool
{

    /**
     * @defgroup cfvtool_random_field Random permeability
     * @brief Heterogeneous reservoirs with a log-normal permeability.
     * @{
     */

    /**
     * @brief Log-normal permeability, one value per interior cell.
     * @param Nx, Ny Number of cells.
     * @param k_avg Arithmetic mean permeability; the result has the same unit.
     * @param V_dp Dykstra-Parsons coefficient in [0, 1). Zero gives a uniform field.
     * @param clx, cly Correlation lengths as a fraction of the domain length in x and y.
     * @param seed Number that selects the realisation. The same seed gives the same field on
     *             every platform.
     *
     * \f$\ln k\f$ has standard deviation \f$s=-\ln(1-V_{dp})\f$ and mean
     * \f$\ln k_{avg}-s^2/2\f$. The field is periodic. With correlation lengths near 1 or above,
     * one realisation covers only part of the distribution, so its mean can be far from \p k_avg.
     */
    MatrixXd field2d(int Nx, int Ny, double k_avg, double V_dp, double clx, double cly, unsigned seed = 1);

    /**
     * @overload Field built from given standard normal numbers.
     *
     * Pass the output of MATLAB `randn(Nx,Ny)` to get the field that MATLAB `field2d` makes of it.
     */
    MatrixXd field2d(const MatrixXd &normal, double k_avg, double V_dp, double clx, double cly);

    /** @} */ // cfvtool_random_field

} // namespace CFVTool

#endif // CFVTOOL_RANDOM_FIELD_H
