/**
 * @file TwoPhaseFlow.cpp
 * @brief Corey relative permeability and Brooks-Corey capillary pressure.
 */

#include "physics/TwoPhaseFlow.hpp"

#include <cmath>

namespace CFVTool
{
    namespace
    {

        /**
         * Saturation where the drainage curve changes from the power law to the exponential.
         * The two parts join with equal value; their slopes agree only approximately.
         */
        double transitionSaturation(double pce, double swc, double labda, double pc_max)
        {
            const double a = 1.0 - labda * std::log(pc_max / pce);
            return swc + (a + std::sqrt(a * a + 4.0 * swc / (1.0 - swc))) / 2.0 * (1.0 - swc);
        }

        double powerLaw(double sw, double pce, double swc, double labda)
        {
            return pce * std::pow((sw - swc) / (1.0 - swc), -1.0 / labda);
        }

        double oilWetWeight(double teta, double b) { return std::pow(0.5 * (1.0 - std::cos(teta)), b); }
        double waterWetWeight(double teta, double b) { return std::pow(0.5 * (1.0 + std::cos(teta)), b); }

    } // namespace

    double sw_normalized(double sw, double swc, double sor)
    {
        if (sw >= 1.0 - sor)
            return 1.0;
        return sw > swc ? (sw - swc) / (1.0 - sor - swc) : 0.0;
    }

    double krw(double sw, double krw0, double sor, double swc, double nw)
    {
        if (sw <= 1.0 - sor || sor <= 0.0)
        {
            return krw0 * std::pow(sw_normalized(sw, swc, sor), nw);
        }
        return 1.0 - (1.0 - krw0) / sor * (1.0 - sw);
    }

    double kro(double sw, double kro0, double sor, double swc, double no)
    {
        if (sw >= swc || swc <= 0.0)
        {
            return kro0 * std::pow(1.0 - sw_normalized(sw, swc, sor), no);
        }
        return 1.0 + (kro0 - 1.0) / swc * sw;
    }

    double dkrwdsw(double sw, double krw0, double sor, double swc, double nw)
    {
        if (sw <= 1.0 - sor || sor <= 0.0)
        {
            return nw * krw0 / (1.0 - sor - swc) * std::pow(sw_normalized(sw, swc, sor), nw - 1.0);
        }
        return (1.0 - krw0) / sor;
    }

    double dkrodsw(double sw, double kro0, double sor, double swc, double no)
    {
        if (sw >= swc || swc <= 0.0)
        {
            return -kro0 * no / (1.0 - sor - swc) * std::pow(1.0 - sw_normalized(sw, swc, sor), no - 1.0);
        }
        return (kro0 - 1.0) / swc;
    }

    double pc_drain(double sw, double pce, double swc, double labda, double pc_max)
    {
        if (sw <= 0.0)
            return pc_max;
        const double sw0 = transitionSaturation(pce, swc, labda, pc_max);
        if (sw > sw0)
            return powerLaw(sw, pce, swc, labda);

        const double logPcs = std::log(powerLaw(sw0, pce, swc, labda));
        return std::exp((logPcs - std::log(pc_max)) / sw0 * (sw - sw0) + logPcs);
    }

    double dpc_drain(double sw, double pce, double swc, double labda, double pc_max)
    {
        if (sw < 0.0)
            return 0.0;
        const double s = std::fmax(sw, transitionSaturation(pce, swc, labda, pc_max));
        return -powerLaw(s, pce, swc, labda) / (labda * (s - swc));
    }

    double pc_imb(double sw, double pce, double swc, double sor, double teta, double labda, double b,
                  double pc_max)
    {
        return waterWetWeight(teta, b) * pc_drain(sw, pce, swc, labda, pc_max) -
               oilWetWeight(teta, b) * pc_drain(1.0 - sw, pce, sor, labda, pc_max);
    }

    double dpc_imb(double sw, double pce, double swc, double sor, double teta, double labda, double b,
                   double pc_max)
    {
        return waterWetWeight(teta, b) * dpc_drain(sw, pce, swc, labda, pc_max) +
               oilWetWeight(teta, b) * dpc_drain(1.0 - sw, pce, sor, labda, pc_max);
    }

    double sw_zero_pc_imb(double swc, double sor, double teta, double labda, double b)
    {
        // Written with cos(teta) in the numerator, so teta = pi needs no special case.
        const double water = std::pow(1.0 + std::cos(teta), b * labda);
        const double oil = std::pow(1.0 - std::cos(teta), b * labda);
        return ((1.0 - swc) * (1.0 - sor) * water + swc * (1.0 - sor) * oil) /
               ((1.0 - swc) * water + (1.0 - sor) * oil);
    }

} // namespace CFVTool
