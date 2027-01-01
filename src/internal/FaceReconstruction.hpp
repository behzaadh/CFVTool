/**
 * @file FaceReconstruction.hpp
 * @brief Upwind face values and TVD corrections shared by the means and convection terms.
 */

#ifndef CFVTOOL_FACE_RECONSTRUCTION_H
#define CFVTOOL_FACE_RECONSTRUCTION_H

#include "internal/GridGeometry.hpp"

#include <limits>

namespace CFVTool
{
    namespace internal
    {

        /** @brief \p v, kept away from zero so that it can be used as a divisor. */
        inline double fsign(double v)
        {
            const double eps = std::numeric_limits<double>::epsilon();
            if (std::fabs(v) >= eps)
            {
                return v;
            }
            return v < 0.0 ? -eps : eps;
        }

        /**
         * @brief Upwind value at face \p q between cells \p lo and \p hi.
         *
         * Inflow through a domain boundary uses the boundary value, i.e. the mean of ghost and
         * interior cell.
         */
        inline double upwindValue(const double *phi, Index lo, Index hi, int q, int n, double u)
        {
            const bool inflow = (u > 0.0 && q == 0) || (u < 0.0 && q == n);
            if (u == 0.0 || inflow)
            {
                return 0.5 * (phi[lo] + phi[hi]);
            }
            return u > 0.0 ? phi[lo] : phi[hi];
        }

        /**
         * @brief Limited second-order correction to add to `upwindValue`.
         * @param w Padded cell widths along the axis.
         */
        template <typename Limiter>
        double tvdCorrection(const double *phi, Index lo, Index hi, int q, int n, double u,
                             const VectorXd &w, const Limiter &limiter)
        {
            if (u == 0.0 || (u > 0.0 && q == 0) || (u < 0.0 && q == n))
            {
                return 0.0;
            }
            const Index step = hi - lo;
            const double here = (phi[hi] - phi[lo]) / (0.5 * (w[q] + w[q + 1]));
            if (u > 0.0)
            {
                const double behind = (phi[lo] - phi[lo - step]) / (0.5 * (w[q - 1] + w[q]));
                return 0.5 * limiter(behind / fsign(here)) * (phi[hi] - phi[lo]);
            }
            const double behind = (phi[hi + step] - phi[hi]) / (0.5 * (w[q + 1] + w[q + 2]));
            return 0.5 * limiter(behind / fsign(here)) * (phi[lo] - phi[hi]);
        }

    } // namespace internal
} // namespace CFVTool

#endif
