/**
 * @file SteamTables.hpp
 * @brief Properties of water and steam from the IAPWS industrial formulation (IAPWS-IF97).
 *
 * @details
 * Needs the CMake option `CFVTOOL_ENABLE_FLUID_PROPERTIES=ON`. `cfvtool.h` does not include this
 * header.
 *
 * MATLAB: `matlab/PhysicalProperties/IAPWS_IF97.m` by Mark Mikofski. MATLAB
 * `IAPWS_IF97('v_pT', p, T)` becomes `IF97::v_pT(p, T)`. The functions take and return single
 * numbers; apply them to fields with `celleval` and `funceval`:
 *
 * ```cpp
 * auto mu = celleval(IF97::mu_pT, p, T); // p and T are CellVariables in MPa and K
 * ```
 *
 * **Units follow the steam tables, not SI:** pressure in MPa, enthalpy in kJ/kg, heat capacity
 * in kJ/kg/K. Temperature is in K, specific volume in m^3/kg, viscosity in Pa.s and thermal
 * conductivity in W/m/K.
 *
 * | Symbol in the names | Meaning |
 * |---------------------|---------|
 * | `_pT`, `_ph` | function of pressure and temperature, or pressure and enthalpy |
 * | `L`, `V` | saturated liquid, saturated vapour |
 * | `dvdp_ph` | derivative of v with respect to p at constant h |
 *
 * The range is 273.16 K to 1073.15 K and 611.657 Pa to 100 MPa. Outside it, or above the critical
 * point for the saturation functions, the result is NaN. At a pressure exactly equal to the
 * saturation pressure, the `_pT` functions return the vapour.
 *
 * The functions of (p, h) also cover mixtures of liquid and vapour. They use the explicit
 * backward equations of IF97, which agree with the (p, T) functions to about 0.025 K.
 *
 * Differences from MATLAB:
 * - `dhLdp_p`, `dhVdp_p`, and `dvdp_ph` and `dmudp_ph` inside the two-phase region: above
 *   16.53 MPa, MATLAB has the wrong sign in the terms with the slope of the saturation line.
 * - The functions of the separate regions (`v1_pT`, `T2a_ph`, ...) are not public here.
 */

#ifndef CFVTOOL_STEAM_TABLES_H
#define CFVTOOL_STEAM_TABLES_H

namespace CFVTool
{

    /** @brief Water and steam properties; see @ref cfvtool_steam_tables. */
    namespace IF97
    {

        /**
         * @defgroup cfvtool_steam_tables Steam tables
         * @brief IAPWS-IF97 properties of water and steam. Pressure in MPa, enthalpy in kJ/kg.
         * @{
         */

        /** @brief Saturation pressure [MPa] at temperature \p T [K]. */
        double psat_T(double T);
        /** @brief Saturation temperature [K] at pressure \p p [MPa]. */
        double Tsat_p(double p);
        /** @brief Slope of the saturation line [K/MPa]. */
        double dTsatdpsat_p(double p);

        /** @brief Specific volume [m^3/kg]; the density is its inverse. */
        double v_pT(double p, double T);
        /** @brief Specific enthalpy [kJ/kg]. */
        double h_pT(double p, double T);
        /** @brief Dynamic viscosity [Pa.s] (IAPWS 2008, without the critical enhancement). */
        double mu_pT(double p, double T);
        /** @brief Thermal conductivity [W/m/K] (IAPWS 1985, revised 2008, industrial equation). */
        double k_pT(double p, double T);

        /** @brief Temperature [K]. */
        double T_ph(double p, double h);
        /** @brief Specific volume [m^3/kg]. */
        double v_ph(double p, double h);
        /** @brief Isobaric heat capacity [kJ/kg/K]; infinite for a mixture of liquid and vapour. */
        double cp_ph(double p, double h);
        /** @brief Dynamic viscosity [Pa.s], evaluated at the mixture density inside the two-phase region. */
        double mu_ph(double p, double h);
        /** @brief Thermal conductivity [W/m/K], evaluated at the mixture density inside the two-phase region. */
        double k_ph(double p, double h);

        /** @brief Derivative of v with respect to p at constant h [m^3/kg/MPa]. */
        double dvdp_ph(double p, double h);
        /** @brief Derivative of v with respect to h at constant p [m^3/kJ]. */
        double dvdh_ph(double p, double h);
        /** @brief Derivative of T with respect to p at constant h [K/MPa]. */
        double dTdp_ph(double p, double h);
        /** @brief Derivative of the viscosity with respect to p at constant h [Pa.s/MPa]. */
        double dmudp_ph(double p, double h);
        /** @brief Derivative of the viscosity with respect to h at constant p [Pa.s/(kJ/kg)]. */
        double dmudh_ph(double p, double h);

        /** @brief Specific volume of saturated liquid [m^3/kg]. */
        double vL_p(double p);
        /** @brief Specific volume of saturated vapour [m^3/kg]. */
        double vV_p(double p);
        /** @brief Enthalpy of saturated liquid [kJ/kg]. */
        double hL_p(double p);
        /** @brief Enthalpy of saturated vapour [kJ/kg]. */
        double hV_p(double p);
        /** @brief Derivative of `hL_p` along the saturation line [kJ/kg/MPa]. */
        double dhLdp_p(double p);
        /** @brief Derivative of `hV_p` along the saturation line [kJ/kg/MPa]. */
        double dhVdp_p(double p);

        /** @} */ // cfvtool_steam_tables

    } // namespace IF97

} // namespace CFVTool

#endif // CFVTOOL_STEAM_TABLES_H
