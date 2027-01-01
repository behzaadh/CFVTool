/**
 * @file PowerSum.hpp
 * @brief Sums of power terms \f$\sum n\,x^I y^J\f$ whose exponents are known at compile time.
 *
 * @details
 * The table of terms is a template argument. The compiler writes out the sum term by term, with
 * every integer power as a fixed sequence of multiplications that terms can share.
 */

#ifndef CFVTOOL_POWER_SUM_H
#define CFVTOOL_POWER_SUM_H

#include <cstddef>
#include <iterator>
#include <utility>

namespace CFVTool
{
    namespace internal
    {

        /** @brief One term \f$n\,x^I y^J\f$. */
        struct Term
        {
            int I, J;
            double n;
        };

        /** @brief \f$x^N\f$ for an integer constant, by repeated squaring. */
        template <int N>
        constexpr double power(double x)
        {
            if constexpr (N < 0)
            {
                return power<-N>(1.0 / x);
            }
            else
            {
                double base = x, result = 1.0;
                for (int k = N; k > 0; k >>= 1)
                {
                    if (k & 1)
                        result *= base;
                    base *= base;
                }
                return result;
            }
        }

        /** @brief First and second derivatives of a power sum. */
        struct Derivatives
        {
            double x = 0, y = 0, xx = 0, yy = 0, xy = 0;
        };

        template <const auto &Terms, std::size_t... K>
        double powerSum(double x, double y, std::index_sequence<K...>)
        {
            double s = 0.0;
            ((s += Terms[K].n * power<Terms[K].I>(x) * power<Terms[K].J>(y)), ...);
            return s;
        }

        template <const auto &Terms, std::size_t K>
        void addDerivatives(Derivatives &d, double x, double y)
        {
            constexpr Term t = Terms[K];
            const double a = t.n * power<t.I>(x), b = power<t.J>(y);
            if constexpr (t.I != 0)
            {
                const double ax = t.n * t.I * power<t.I - 1>(x);
                d.x += ax * b;
                if constexpr (t.I != 1)
                    d.xx += ax * (t.I - 1) / x * b;
                if constexpr (t.J != 0)
                    d.xy += ax * (t.J * power<t.J - 1>(y));
            }
            if constexpr (t.J != 0)
            {
                const double by = t.J * power<t.J - 1>(y);
                d.y += a * by;
                if constexpr (t.J != 1)
                    d.yy += a * by * (t.J - 1) / y;
            }
        }

        template <const auto &Terms, std::size_t... K>
        Derivatives powerSumDerivatives(double x, double y, std::index_sequence<K...>)
        {
            Derivatives d;
            (addDerivatives<Terms, K>(d, x, y), ...);
            return d;
        }

        /** @brief Sum of all terms of the table \p Terms. */
        template <const auto &Terms>
        double powerSum(double x, double y)
        {
            return powerSum<Terms>(x, y, std::make_index_sequence<std::size(Terms)>{});
        }

        /** @brief Derivatives of the sum of all terms of the table \p Terms. */
        template <const auto &Terms>
        Derivatives powerSumDerivatives(double x, double y)
        {
            return powerSumDerivatives<Terms>(x, y, std::make_index_sequence<std::size(Terms)>{});
        }

    } // namespace internal
} // namespace CFVTool

#endif // CFVTOOL_POWER_SUM_H
