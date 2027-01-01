/**
 * @file TwoPhaseFlow.hpp
 * @brief Relative permeability and capillary pressure for water-oil flow in porous media.
 *
 * @details
 * All functions take and return single numbers. Apply them to fields with `celleval` and
 * `funceval`, where every parameter may be a field or a constant:
 *
 * ```cpp
 * auto lambda_w = lw * funceval(krw, sw_face, krw0, sor, swc, nw);
 * ```
 *
 * The formulas are those of `matlab/FieldGeology/`. They stay continuous outside
 * the physical range \f$S_{wc} \le S_w \le 1-S_{or}\f$, which Newton iterations can leave.
 *
 * | Symbol | Argument |
 * |--------|----------|
 * | \f$S_w\f$ water saturation | `sw` |
 * | \f$S_{wc}\f$ connate water, \f$S_{or}\f$ residual oil | `swc`, `sor` |
 * | end-point relative permeabilities | `krw0`, `kro0` |
 * | Corey exponents | `nw`, `no` |
 * | capillary entry pressure [Pa] | `pce` |
 * | pore size distribution index | `labda` |
 * | contact angle [rad] | `teta` |
 */

#ifndef CFVTOOL_TWO_PHASE_FLOW_H
#define CFVTOOL_TWO_PHASE_FLOW_H

namespace CFVTool
{

    /**
     * @defgroup cfvtool_two_phase Two-phase flow functions
     * @brief Corey relative permeability and Brooks-Corey capillary pressure.
     * @{
     */

    /** @brief Normalized saturation \f$(S_w-S_{wc})/(1-S_{or}-S_{wc})\f$, limited to [0, 1]. */
    double sw_normalized(double sw, double swc, double sor);

    /** @brief Water relative permeability; rises linearly from `krw0` to 1 above \f$1-S_{or}\f$. */
    double krw(double sw, double krw0, double sor, double swc, double nw);
    /** @brief Oil relative permeability; rises linearly from `kro0` to 1 below \f$S_{wc}\f$. */
    double kro(double sw, double kro0, double sor, double swc, double no);
    /** @brief Derivative of `krw` with respect to \f$S_w\f$. */
    double dkrwdsw(double sw, double krw0, double sor, double swc, double nw);
    /** @brief Derivative of `kro` with respect to \f$S_w\f$. */
    double dkrodsw(double sw, double kro0, double sor, double swc, double no);

    /**
     * @brief Drainage capillary pressure \f$p_{ce}\,((S_w-S_{wc})/(1-S_{wc}))^{-1/\lambda}\f$ [Pa].
     *
     * Close to \f$S_{wc}\f$, where this diverges, the curve continues as an exponential that
     * reaches \p pc_max at \f$S_w=0\f$.
     */
    double pc_drain(double sw, double pce, double swc, double labda, double pc_max = 1.0e7);

    /**
     * @brief Slope of the drainage curve.
     *
     * As in MATLAB, the slope is held constant on the exponential part near \f$S_{wc}\f$. It is
     * the exact derivative of `pc_drain` only above that part.
     */
    double dpc_drain(double sw, double pce, double swc, double labda, double pc_max = 1.0e7);

    /** @brief Imbibition capillary pressure for contact angle \p teta and wetting exponent \p b. */
    double pc_imb(double sw, double pce, double swc, double sor, double teta, double labda, double b,
                  double pc_max = 1.0e7);
    /** @brief Slope of `pc_imb`, built from `dpc_drain`. */
    double dpc_imb(double sw, double pce, double swc, double sor, double teta, double labda, double b,
                   double pc_max = 1.0e7);
    /**
     * @brief Water saturation at which `pc_imb` is zero.
     *
     * Exact while the zero lies on the power-law part of both curves. MATLAB `sw_zero_pc_imb.m`
     * has \f$(1-S_{wc})^2\f$ where the derivation gives \f$(1-S_{wc})(1-S_{or})\f$, so the two
     * differ unless \f$S_{wc}=S_{or}\f$.
     */
    double sw_zero_pc_imb(double swc, double sor, double teta, double labda, double b);

    /** @} */ // cfvtool_two_phase

} // namespace CFVTool

#endif // CFVTOOL_TWO_PHASE_FLOW_H
