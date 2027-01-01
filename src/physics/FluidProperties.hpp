/**
 * @file FluidProperties.hpp
 * @brief Density, viscosity and solubility of CO2, CO2-brine mixtures and nitrogen.
 *
 * @details
 * Needs the CMake option `CFVTOOL_ENABLE_FLUID_PROPERTIES=ON`. `cfvtool.h` does not include this
 * header.
 *
 * MATLAB: `matlab/PhysicalProperties/`. All functions take temperature in K and pressure in Pa
 * and work on single numbers. Apply them to fields with `celleval`:
 *
 * ```cpp
 * auto c_gas = celleval(CO2GasDensity, T, p); // mol/m^3
 * auto m_eq = celleval([](double T, double p) { return DuanSun(T, p, 1.0).m_CO2; }, T, p);
 * ```
 *
 * Where a function has no solution, the result is NaN. Apart from that, the ranges given below
 * are not checked.
 *
 * Differences from MATLAB:
 * - `DuanLiquidDensity`: the brine density of Batzle and Wang needs the temperature in degC.
 *   MATLAB uses K, which adds 11 to 20 kg/m^3 to brine at 25 degC and more when it is hot.
 * - `JacobsenStewart_N2`: one exponential in MATLAB lacks its minus sign. Its densities are wrong,
 *   and often negative, at high pressure. `N2viscosity` uses this density.
 * - `CO2GasDensity` and `DuanSun` take the stable phase below the critical temperature. MATLAB
 *   fails for most liquid CO2 below 80 bar.
 * - `T_given_hP` needs no initial guess and also works in the two-phase region.
 *
 * `DuanMollerWeare.m` is unfinished in MATLAB (it returns nothing). Its equation of state for CO2
 * is part of `DuanSun`.
 */

#ifndef CFVTOOL_FLUID_PROPERTIES_H
#define CFVTOOL_FLUID_PROPERTIES_H

#include "cfvtool.h"

namespace CFVTool
{

    /**
     * @defgroup cfvtool_fluid_properties Fluid properties
     * @brief CO2, CO2-brine and nitrogen. Temperature in K, pressure in Pa.
     * @see cfvtool_steam_tables for water and steam
     * @{
     */

    /**
     * @name Pure CO2
     * Equation of state with 12 terms by Span and Wagner for technical use, from the triple point
     * (216.6 K) up to 100 MPa.
     * @{
     */

    /** @brief Which density to take when liquid and gas are both possible. */
    enum class CO2Phase
    {
        Stable, ///< The phase with the lowest Gibbs energy.
        Vapour, ///< The gas, also above the saturation pressure as long as it can exist.
        Liquid  ///< The liquid, also below the saturation pressure as long as it can exist.
    };

    /** @brief Helmholtz energy A(T, V, N): derivatives with respect to (T, V, N). */
    struct CO2State
    {
        Eigen::Vector3d g; ///< Gradient: -entropy [J/K], -pressure [Pa], chemical potential [J/mol].
        Eigen::Matrix3d H; ///< Second derivatives.
    };

    /** @brief State of \p N mol CO2 in the volume \p V [m^3]. */
    CO2State co2_sw(double T, double V, double N = 1.0);

    /** @brief Molar density [mol/m^3]. */
    double CO2GasDensity(double T, double p);
    /** @brief Volume [m^3] of \p N mol CO2. */
    double V_given_TPN(double T, double P, double N = 1.0, CO2Phase phase = CO2Phase::Stable);
    /** @brief Pressure [Pa] of \p N mol CO2 in the volume \p V [m^3]. */
    double P_given_TVN(double T, double V, double N = 1.0);
    /** @brief Molar enthalpy [J/mol]; the heat of formation (-393.51 kJ/mol) is included. */
    double h_given_TVN(double T, double V, double N = 1.0);
    /**
     * @brief Temperature [K] of CO2 with molar enthalpy \p h [J/mol] at pressure \p P [Pa].
     *
     * In the two-phase region this is the saturation temperature. The result is NaN below the
     * triple point temperature and above 1100 K.
     */
    double T_given_hP(double h, double P);

    /** @} */

    /**
     * @name CO2 in water and brine
     * @{
     */

    /** @brief Result of `DuanSun`. */
    struct CO2Solubility
    {
        double m_CO2; ///< CO2 in the liquid [mol per kg of water].
        double y_CO2; ///< Mole fraction of CO2 in the gas.
    };

    /**
     * @brief Solubility of CO2 in water or NaCl brine, model of Duan and Sun (2003).
     * @param m_salt NaCl [mol per kg of water].
     *
     * For 273 K to 533 K, up to 200 MPa and 4.3 mol/kg NaCl. Below the vapour pressure of water
     * there is no CO2-rich gas, and both results are zero.
     */
    CO2Solubility DuanSun(double T, double p, double m_salt = 0.0);

    /** @brief Result of `DuanLiquidDensity` [kg/m^3]. */
    struct LiquidDensity
    {
        double rho;       ///< Water or brine with the dissolved CO2.
        double rho_brine; ///< The same liquid without CO2.
    };

    /**
     * @brief Density of water or NaCl brine with dissolved CO2, model of Duan et al. (2008).
     * @param x_CO2, x_salt Mole fractions in the liquid.
     *
     * Up to 647 K and 100 MPa. The density of the brine itself comes from Batzle and Wang (1992).
     */
    LiquidDensity DuanLiquidDensity(double T, double p, double x_CO2, double x_salt = 0.0);

    /** @brief Result of `ViscosityCO2brine` and `ViscosityCO2Water` [Pa.s]. */
    struct LiquidViscosity
    {
        double mu;       ///< Water or brine with the dissolved CO2.
        double mu_water; ///< Pure water.
        double mu_brine; ///< Brine without CO2.
    };

    /**
     * @brief Viscosity of NaCl brine with dissolved CO2.
     * @param x_CO2 Mole fraction of CO2 in the liquid.
     * @param m_salt NaCl [mol per kg of water].
     *
     * As in MATLAB, the effect of CO2 is scaled with its solubility in pure water, also for brine.
     */
    LiquidViscosity ViscosityCO2brine(double T, double p, double x_CO2, double m_salt);
    /** @brief Viscosity of water with dissolved CO2: `ViscosityCO2brine` without salt. */
    LiquidViscosity ViscosityCO2Water(double T, double p, double x_CO2);

    /** @} */

    /**
     * @name Nitrogen
     * @{
     */

    /**
     * @brief Molar density of N2 [mol/m^3], equation of state of Jacobsen and Stewart (1973).
     *
     * As in MATLAB, the pressure is the first argument. Below the critical temperature (126.2 K)
     * the result is the gas density as long as the gas can exist.
     */
    double JacobsenStewart_N2(double p, double T);
    /** @brief Viscosity of N2 [Pa.s], Lemmon and Jacobsen (2004). The pressure is the first argument. */
    double N2viscosity(double p, double T);

    /** @} */

    /** @} */ // cfvtool_fluid_properties

} // namespace CFVTool

#endif // CFVTOOL_FLUID_PROPERTIES_H
