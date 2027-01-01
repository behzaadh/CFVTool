// Water and steam properties, IAPWS-IF97.
//
// Translated from matlab/PhysicalProperties/IAPWS_IF97.m
// (https://github.com/mikofski/IAPWS_IF97), which has this licence:
//
// Copyright (c) 2013, Mark Mikofski
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in
//       the documentation and/or other materials provided with the distribution
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

#include "physics/SteamTables.hpp"
#include "internal/IF97Coefficients.hpp"

#include <cmath>
#include <limits>

namespace CFVTool
{
    namespace IF97
    {
        namespace
        {

            using IF97Tables::Term;

            constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

            constexpr double R = 0.461526;                         // [kJ/kg/K] gas constant of water
            constexpr double Tc = 647.096, pc = 22.064;            // [K], [MPa] critical point
            constexpr double rhoc = 322.0;                         // [kg/m^3] critical density
            constexpr double Tmin = 273.16, Tmax = 1073.15;        // [K] range of the tables
            constexpr double pmax = 100.0;                         // [MPa]
            constexpr double TB13 = 623.15, TB23 = 863.15;         // [K] limits of region 3
            constexpr double p2ab = 4.0, T2bcsat = 554.485;        // [MPa], [K] limits inside region 2
            constexpr double p3cd = 19.00881189173929;             // [MPa] where T3cd_p crosses the saturation line
            constexpr double p3y = 21.93161551, p3z = 21.90096265; // [MPa] limits near the critical point
            constexpr double kJ_per_MJ = 1000.0;                   // [(kJ/m^3)/MPa]

            /** x^n for an integer n. */
            double ipow(double x, int n)
            {
                double base = n < 0 ? 1.0 / x : x, result = 1.0;
                for (unsigned k = n < 0 ? -n : n; k; k >>= 1)
                {
                    if (k & 1u)
                        result *= base;
                    base *= base;
                }
                return result;
            }

            /** sum n x^I y^J. */
            template <int Count>
            double sum(const Term (&terms)[Count], double x, double y)
            {
                double s = 0.0;
                for (const Term &t : terms)
                    s += t.n * ipow(x, t.I) * ipow(y, t.J);
                return s;
            }

            /** First and second derivatives of sum n x^I y^J. */
            struct Derivatives
            {
                double x = 0, y = 0, xx = 0, yy = 0, xy = 0;
            };

            template <int Count>
            Derivatives derivatives(const Term (&terms)[Count], double x, double y)
            {
                Derivatives d;
                for (const Term &t : terms)
                {
                    const double a = t.n * ipow(x, t.I), b = ipow(y, t.J);
                    const double ax = t.I ? t.n * t.I * ipow(x, t.I - 1) : 0.0;
                    const double by = t.J ? t.J * ipow(y, t.J - 1) : 0.0;
                    d.x += ax * b;
                    d.y += a * by;
                    d.xy += ax * by;
                    if (t.I > 1 || t.I < 0)
                        d.xx += ax * (t.I - 1) / x * b;
                    if (t.J > 1 || t.J < 0)
                        d.yy += a * by * (t.J - 1) / y;
                }
                return d;
            }

            // ------------------------------------------------------------------ fundamental equations

            /** State in region 1 or 2. */
            struct GibbsState
            {
                double v, h, cp;
                double alpha; // [1/K] thermal expansion
                double kappa; // [1/MPa] isothermal compressibility
            };

            /** Properties from the derivatives of the dimensionless Gibbs energy. */
            GibbsState fromGibbs(const Derivatives &g, double T, double tau, double pstar)
            {
                GibbsState s;
                s.v = R * T / (kJ_per_MJ * pstar) * g.x;
                s.h = R * T * tau * g.y;
                s.cp = -R * tau * tau * g.yy;
                s.alpha = (1.0 - tau * g.xy / g.x) / T;
                s.kappa = -g.xx / g.x / pstar;
                return s;
            }

            GibbsState region1(double p, double T)
            {
                const double pstar = 16.53, tau = 1386.0 / T;
                Derivatives g = derivatives(IF97Tables::region1, 7.1 - p / pstar, tau - 1.222);
                g.x = -g.x; // the first argument is 7.1 - pi
                g.xy = -g.xy;
                return fromGibbs(g, T, tau, pstar);
            }

            GibbsState region2(double p, double T)
            {
                const double tau = 540.0 / T;
                const Derivatives ideal = derivatives(IF97Tables::region2ideal, 1.0, tau);
                Derivatives g = derivatives(IF97Tables::region2, p, tau - 0.5);
                g.x += 1.0 / p;
                g.xx -= 1.0 / (p * p);
                g.y += ideal.y;
                g.yy += ideal.yy;
                return fromGibbs(g, T, tau, 1.0);
            }

            /** State in region 3, where IF97 gives the Helmholtz energy as a function of density. */
            struct HelmholtzState
            {
                double h, cp, cv;
                double alphap; // [1/K] relative pressure coefficient
                double betap;  // [kg/m^3] isothermal stress coefficient
            };

            HelmholtzState region3(double rho, double T)
            {
                const double n0 = 1.0658070028513, tau = Tc / T, delta = rho / rhoc;
                Derivatives f = derivatives(IF97Tables::region3, delta, tau);
                f.x += n0 / delta;
                f.xx -= n0 / (delta * delta);
                HelmholtzState s;
                s.h = R * (Tc * f.y + T * delta * f.x);
                s.cv = -R * tau * tau * f.yy;
                const double a = delta * (f.x - tau * f.xy);
                s.cp = s.cv + R * a * a / (delta * (2.0 * f.x + delta * f.xx));
                s.alphap = (1.0 - tau * f.xy / f.x) / T;
                s.betap = rho * (2.0 + delta * f.xx / f.x);
                return s;
            }

            // ------------------------------------------------------------------ saturation line

            // Coefficients n1 to n10 of the saturation equation.
            constexpr double nS[] = {1167.0521452767, -724213.16703206, -17.073846940092, 12020.82470247,
                                     -3232555.0322333, 14.91510861353, -4823.2657361591, 405113.40542057,
                                     -0.23855557567849, 650.17534844798};

            // ------------------------------------------------------------------ region boundaries

            double h2bc_p(double p) { return 2652.6571908428 + std::sqrt((p - 4.5257578905948) / 1.2809002730136e-4); }
            double h3ab_p(double p) { return 2014.64004206875 + p * (3.74696550136983 + p * (-0.0219921901054187 + p * 8.7513168600995e-5)); }
            double TB23_p(double p) { return 572.54459862746 + std::sqrt((p - 13.91883977887) / 1.0192970039326e-3); }
            double pB23_T(double T) { return 348.05185628969 + T * (-1.1671859879975 + T * 1.0192970039326e-3); }

            double cubic(double x, double a, double b, double c, double d) { return a + x * (b + x * (c + x * d)); }

            /** n1 + n2 L + n3 L^2 + n4/L + n5/L^2 with L = ln(p). */
            double logPolynomial(double p, double n1, double n2, double n3, double n4, double n5)
            {
                const double L = std::log(p);
                return n1 + L * (n2 + L * n3) + (n4 + n5 / L) / L;
            }

            double T3ab_p(double p) { return logPolynomial(p, 1547.93642129415, -187.661219490113, 21.3144632222113, -1918.87498864292, 918.419702359447); }
            double T3cd_p(double p) { return cubic(p, 585.276966696349, 2.78233532206915, -0.0127283549295878, 1.59090746562729e-4); }
            double T3ef_p(double p) { return 3.727888004 * (p - pc) + Tc; }
            double T3gh_p(double p) { return -24928.4240900418 + p * cubic(p, 4281.43584791546, -269.02917314013, 7.51608051114157, -0.0787105249910383); }
            double T3ij_p(double p) { return 584.814781649163 + p * cubic(p, -0.616179320924617, 0.260763050899562, -0.00587071076864459, 5.15308185433082e-5); }
            double T3jk_p(double p) { return 617.229772068439 + p * cubic(p, -7.70600270141675, 0.697072596851896, -0.0157391839848015, 1.37897492684194e-4); }
            double T3mn_p(double p) { return cubic(p, 535.339483742384, 7.61978122720128, -0.158365725441648, 0.00192871054508108); }
            double T3op_p(double p) { return logPolynomial(p, 969.461372400213, -332.500170441278, 64.2859598466067, 773.845935768222, -1523.13732937084); }
            double T3qu_p(double p) { return cubic(p, 565.603648239126, 5.29062258221222, -0.102020639611016, 0.00122240301070145); }
            double T3rx_p(double p) { return cubic(p, 584.561202520006, -1.02961025163669, 0.243293362700452, -0.00294905044740799); }
            double T3uv_p(double p) { return cubic(p, 528.199646263062, 8.90579602135307, -0.222814134903755, 0.00286791682263697); }
            double T3wx_p(double p) { return logPolynomial(p, 7.2805260914538, 97.3505869861952, 14.7370491183191, 329.196213998375, 873.371668682417); }

            // ------------------------------------------------------------------ volume in region 3

            /** Subregion ('a' to 'z') of region 3. On the saturation line this is the liquid side. */
            char subregion3(double p, double T)
            {
                static const double p3q = psat_T(643.15); // [MPa]
                if (p > 40.0)
                    return T <= T3ab_p(p) ? 'a' : 'b';
                if (p <= p3cd)
                    return T <= Tsat_p(p) ? 'c' : 't';
                if (T <= T3cd_p(p))
                    return 'c';
                if (p > 25.0)
                    return T <= T3ab_p(p) ? 'd' : T <= T3ef_p(p) ? 'e'
                                                                 : 'f';
                if (p <= 20.5)
                    return T <= Tsat_p(p) ? 's' : 't';
                if (T > T3jk_p(p))
                    return 'k';
                if (p <= p3q)
                    return T <= Tsat_p(p) ? 's' : 'r';
                if (p > 22.5)
                {
                    if (T > T3ij_p(p))
                        return 'j';
                    if (T <= T3gh_p(p))
                        return p > 23.5 ? 'g' : 'l';
                    if (p > 23.0)
                        return T <= T3ef_p(p) ? 'h' : 'i';
                    if (T <= T3ef_p(p))
                        return T <= T3mn_p(p) ? 'm' : 'n';
                    return T <= T3op_p(p) ? 'o' : 'p';
                }
                if (T <= T3qu_p(p))
                    return 'q';
                if (T > T3rx_p(p))
                    return 'r';
                // Close to the critical point.
                const bool liquid = T <= (p > pc ? T3ef_p(p) : Tsat_p(p));
                if (liquid)
                {
                    if (p <= p3y || T <= T3uv_p(p))
                        return 'u';
                    return p > 22.11 ? 'v' : 'y';
                }
                if (p <= p3z || T > T3wx_p(p))
                    return 'x';
                return p > 22.11 ? 'w' : 'z';
            }

            double v3(char name, double p, double T)
            {
                const IF97Tables::Subregion &r = IF97Tables::subregions[name - 'a'];
                double x = p / r.p - r.a, y = T / r.T - r.b;
                if (r.c != 1.0)
                    x = std::pow(x, r.c);
                if (r.d != 1.0)
                    y = std::pow(y, r.d);
                double s = 0.0;
                for (int i = 0; i < r.count; ++i)
                    s += r.terms[i].n * ipow(x, r.terms[i].I) * ipow(y, r.terms[i].J);
                return r.v * (r.e == 0.0 ? std::exp(s) : ipow(s, static_cast<int>(r.e)));
            }

            /** Volume of saturated vapour in region 3. */
            double v3V(double p)
            {
                static const double p3q = psat_T(643.15); // [MPa]
                return v3(p <= 20.5 ? 't' : p <= p3q ? 'r'
                                        : p <= p3z   ? 'x'
                                                     : 'z',
                          p, Tsat_p(p));
            }

            /** Volume of saturated liquid in region 3. */
            double v3L(double p)
            {
                static const double p3q = psat_T(643.15); // [MPa]
                return v3(p <= p3cd ? 'c' : p <= p3q ? 's'
                                        : p <= p3y   ? 'u'
                                                     : 'y',
                          p, Tsat_p(p));
            }

            // ------------------------------------------------------------------ viscosity and conductivity

            /** Viscosity [Pa.s] and its derivatives. */
            struct Viscosity
            {
                double mu, dT, drho;
            };

            Viscosity viscosity(double rho, double T)
            {
                // mu = mu0(T) exp(rho sum H (1/T - 1)^I (rho - 1)^J) in reduced variables.
                static constexpr Term H[] = {
                    {0, 0, 0.520094}, {1, 0, 0.0850895}, {2, 0, -1.08374}, {3, 0, -0.289555}, {0, 1, 0.222531}, {1, 1, 0.999115}, {2, 1, 1.88797}, {3, 1, 1.26613}, {5, 1, 0.120573}, {0, 2, -0.281378}, {1, 2, -0.906851}, {2, 2, -0.772479}, {3, 2, -0.489837}, {4, 2, -0.257040}, {0, 3, 0.161913}, {1, 3, 0.257399}, {0, 4, -0.0325372}, {3, 4, 0.0698452}, {4, 5, 0.00872102}, {3, 6, -0.00435673}, {5, 6, -0.000593264}};
                const double t = T / Tc, r = rho / rhoc, u = 1.0 / t;
                const double D = 1.67752 + u * (2.20462 + u * (0.6366564 - u * 0.241605));
                const double dDdu = 2.20462 + u * (2.0 * 0.6366564 - u * 3.0 * 0.241605);
                const double S = sum(H, u - 1.0, r - 1.0);
                const Derivatives dS = derivatives(H, u - 1.0, r - 1.0);
                Viscosity v;
                v.mu = 1e-6 * 100.0 * std::sqrt(t) / D * std::exp(r * S);
                v.dT = v.mu * (0.5 * u + u * u * (dDdu / D - r * dS.x)) / Tc;
                v.drho = v.mu * (S + r * dS.y) / rhoc;
                return v;
            }

            double conductivity(double rho, double T)
            {
                const double t = T / 647.26, r = rho / 317.7;
                const double k0 = std::sqrt(t) * (0.0102811 + t * (0.0299621 + t * (0.0156146 - t * 0.00422464)));
                const double k1 = -0.397070 + 0.400302 * r + 1.060000 * std::exp(-0.171587 * (r + 2.392190) * (r + 2.392190));
                const double dt = std::fabs(t - 1.0) + 0.00308976;
                const double Q = 2.0 + 0.0822994 / std::pow(dt, 0.6);
                const double S = t >= 1.0 ? 1.0 / dt : 10.0932 / std::pow(dt, 0.6);
                const double k2 = (0.0701309 / ipow(t, 10) + 0.0118520) * std::pow(r, 1.8) * std::exp(0.642857 * (1.0 - std::pow(r, 2.8))) +
                                  0.00169937 * S * std::pow(r, Q) * std::exp(Q / (1.0 + Q) * (1.0 - std::pow(r, 1.0 + Q))) -
                                  1.0200 * std::exp(-4.11717 * std::pow(t, 1.5) - 6.17937 / ipow(r, 5));
                return k0 + k1 + k2;
            }

            // ------------------------------------------------------------------ regions

            /** Fixed points of the region map. */
            struct Limits
            {
                double pmin = psat_T(Tmin);       // [MPa] triple point
                double p2bcsat = psat_T(T2bcsat); // [MPa] where the line between 2b and 2c meets saturation
                double pB13sat = psat_T(TB13);    // [MPa] where regions 1, 2, 3 and 4 meet
                double hL = region1(pB13sat, TB13).h, hV = region2(pB13sat, TB13).h;
            };

            const Limits &limits()
            {
                static const Limits values;
                return values;
            }

            /** Region 1, 2 or 3 of a point (p, T), or 0 outside the range. */
            int regionPT(double p, double T)
            {
                if (!(p >= limits().pmin && p <= pmax && T >= Tmin && T <= Tmax))
                    return 0;
                if (T <= TB13)
                    return p > psat_T(T) ? 1 : 2;
                return T < TB23 && p > pB23_T(T) ? 3 : 2;
            }

            enum class Region
            {
                outside,
                r1,
                r2a,
                r2b,
                r2c,
                r3a,
                r3b,
                r4 // liquid and vapour
            };

            Region regionPH(double p, double h)
            {
                const Limits &L = limits();
                if (!(p >= L.pmin && p <= pmax && h >= region1(p, Tmin).h && h <= region2(p, Tmax).h))
                    return Region::outside;
                if (p <= L.pB13sat)
                {
                    const double Ts = Tsat_p(p);
                    if (h <= region1(p, Ts).h)
                        return Region::r1;
                    if (h <= region2(p, Ts).h)
                        return Region::r4;
                    if (p <= p2ab)
                        return Region::r2a;
                }
                else
                {
                    if (h > L.hL && h <= L.hV && p <= 22.0 * sum(IF97Tables::p3sat_h, h / 2600.0 - 1.02, h / 2600.0 - 0.608))
                        return Region::r4;
                    if (h <= region1(p, TB13).h)
                        return Region::r1;
                    if (h <= h3ab_p(p))
                        return Region::r3a;
                    if (h <= region2(p, TB23_p(p)).h)
                        return Region::r3b;
                }
                return p <= L.p2bcsat || h > h2bc_p(p) ? Region::r2b : Region::r2c;
            }

            /** Temperature from the backward equation of a single-phase region. */
            double backwardT(Region region, double p, double h)
            {
                switch (region)
                {
                case Region::r1:
                    return sum(IF97Tables::T1_ph, p, h / 2500.0 + 1.0);
                case Region::r2a:
                    return sum(IF97Tables::T2a_ph, p, h / 2000.0 - 2.1);
                case Region::r2b:
                    return sum(IF97Tables::T2b_ph, p - 2.0, h / 2000.0 - 2.6);
                case Region::r2c:
                    return sum(IF97Tables::T2c_ph, p + 25.0, h / 2000.0 - 1.8);
                case Region::r3a:
                    return 760.0 * sum(IF97Tables::T3a_ph, p / 100.0 + 0.240, h / 2300.0 - 0.615);
                case Region::r3b:
                    return 860.0 * sum(IF97Tables::T3b_ph, p / 100.0 + 0.298, h / 2800.0 - 0.720);
                case Region::r4:
                    return Tsat_p(p);
                default:
                    return NaN;
                }
            }

            /** Volume in region 3a or 3b. */
            double backwardV3(Region region, double p, double h)
            {
                return region == Region::r3a ? 0.0028 * sum(IF97Tables::v3a_ph, p / 100.0 + 0.128, h / 2100.0 - 0.727)
                                             : 0.0088 * sum(IF97Tables::v3b_ph, p / 100.0 + 0.0661, h / 2800.0 - 0.720);
            }

            // ------------------------------------------------------------------ saturated liquid and vapour

            /** One side of the saturation line, with derivatives along the line. */
            struct Saturated
            {
                double v, h, dvdp, dhdp;
            };

            Saturated saturated(double p, bool vapour)
            {
                if (!(p >= limits().pmin && p <= pc))
                    return {NaN, NaN, NaN, NaN};
                const double T = Tsat_p(p), dT = dTsatdpsat_p(p);
                Saturated s;
                if (p <= limits().pB13sat)
                {
                    const GibbsState g = vapour ? region2(p, T) : region1(p, T);
                    s.v = g.v;
                    s.h = g.h;
                    s.dvdp = g.v * (g.alpha * dT - g.kappa);
                    s.dhdp = kJ_per_MJ * g.v * (1.0 - T * g.alpha) + g.cp * dT;
                }
                else
                {
                    s.v = vapour ? v3V(p) : v3L(p);
                    const HelmholtzState f = region3(1.0 / s.v, T);
                    s.h = f.h;
                    // dp = p (alphap dT - betap dv) and dh = T ds + v dp with ds = cv/T dT + p alphap dv
                    s.dvdp = (f.alphap * dT - 1.0 / p) / f.betap;
                    s.dhdp = f.cv * dT + kJ_per_MJ * (T * p * f.alphap * s.dvdp + s.v);
                }
                return s;
            }

            // ------------------------------------------------------------------ state from pressure and enthalpy

            struct State
            {
                double T, v, cp;
                double dvdp, dvdh, dTdp; // at constant h, p and h
            };

            State statePH(double p, double h)
            {
                const Region region = regionPH(p, h);
                State s;
                s.T = backwardT(region, p, h);
                switch (region)
                {
                case Region::outside:
                    return {NaN, NaN, NaN, NaN, NaN, NaN};
                case Region::r4:
                {
                    const Saturated L = saturated(p, false), V = saturated(p, true);
                    const double hfg = V.h - L.h, vfg = V.v - L.v, x = (h - L.h) / hfg;
                    s.cp = std::numeric_limits<double>::infinity();
                    s.v = L.v + x * vfg;
                    s.dvdh = vfg / hfg;
                    s.dvdp = L.dvdp + x * (V.dvdp - L.dvdp) - s.dvdh * (L.dhdp + x * (V.dhdp - L.dhdp));
                    s.dTdp = dTsatdpsat_p(p);
                    break;
                }
                case Region::r3a:
                case Region::r3b:
                {
                    s.v = backwardV3(region, p, h);
                    const HelmholtzState f = region3(1.0 / s.v, s.T);
                    s.cp = f.cp;
                    const double a = s.T * f.alphap - s.v * f.betap, b = f.cv / kJ_per_MJ + p * s.v * f.alphap;
                    s.dvdp = -1.0 / p / (f.betap + f.alphap * p * a / b);
                    s.dvdh = 1.0 / (kJ_per_MJ * p * a + f.betap * (f.cv / f.alphap + kJ_per_MJ * p * s.v));
                    s.dTdp = 1.0 / (f.betap * b / a + f.alphap * p);
                    break;
                }
                default:
                {
                    const GibbsState g = region == Region::r1 ? region1(p, s.T) : region2(p, s.T);
                    s.v = g.v;
                    s.cp = g.cp;
                    s.dvdh = g.v * g.alpha / g.cp;
                    s.dTdp = -kJ_per_MJ * g.v * (1.0 - s.T * g.alpha) / g.cp;
                    s.dvdp = g.v * (g.alpha * s.dTdp - g.kappa);
                }
                }
                return s;
            }

        } // namespace

        // ---------------------------------------------------------------------- public functions

        double psat_T(double T)
        {
            if (!(T >= Tmin && T <= Tc))
                return NaN;
            const double u = T + nS[8] / (T - nS[9]);
            const double A = (u + nS[0]) * u + nS[1];
            const double B = (nS[2] * u + nS[3]) * u + nS[4];
            const double C = (nS[5] * u + nS[6]) * u + nS[7];
            return ipow(2.0 * C / (-B + std::sqrt(B * B - 4.0 * A * C)), 4);
        }

        double Tsat_p(double p)
        {
            static const double pmin = psat_T(Tmin);
            if (!(p >= pmin && p <= pc))
                return NaN;
            const double b = std::sqrt(std::sqrt(p));
            const double E = (b + nS[2]) * b + nS[5];
            const double F = (nS[0] * b + nS[3]) * b + nS[6];
            const double G = (nS[1] * b + nS[4]) * b + nS[7];
            const double D = 2.0 * G / (-F - std::sqrt(F * F - 4.0 * E * G));
            const double s = nS[9] + D;
            return 0.5 * (s - std::sqrt(s * s - 4.0 * (nS[8] + nS[9] * D)));
        }

        double dTsatdpsat_p(double p)
        {
            const double T = Tsat_p(p), b = std::sqrt(std::sqrt(p)), w = T - nS[9], u = T + nS[8] / w;
            // The saturation equation is f(b, u) = 0, a quadratic in b = p^(1/4) and in u(T).
            const double fb = 2.0 * b * (u * u + nS[0] * u + nS[1]) + nS[2] * u * u + nS[3] * u + nS[4];
            const double fu = b * b * (2.0 * u + nS[0]) + b * (2.0 * nS[2] * u + nS[3]) + 2.0 * nS[5] * u + nS[6];
            return -fb / fu / (1.0 - nS[8] / (w * w)) / (4.0 * b * b * b);
        }

        double v_pT(double p, double T)
        {
            switch (regionPT(p, T))
            {
            case 1:
                return region1(p, T).v;
            case 2:
                return region2(p, T).v;
            case 3:
                return v3(subregion3(p, T), p, T);
            default:
                return NaN;
            }
        }

        double h_pT(double p, double T)
        {
            switch (regionPT(p, T))
            {
            case 1:
                return region1(p, T).h;
            case 2:
                return region2(p, T).h;
            case 3:
                return region3(1.0 / v3(subregion3(p, T), p, T), T).h;
            default:
                return NaN;
            }
        }

        double mu_pT(double p, double T) { return viscosity(1.0 / v_pT(p, T), T).mu; }
        double k_pT(double p, double T) { return conductivity(1.0 / v_pT(p, T), T); }

        double T_ph(double p, double h) { return backwardT(regionPH(p, h), p, h); }
        double v_ph(double p, double h) { return statePH(p, h).v; }
        double cp_ph(double p, double h) { return statePH(p, h).cp; }

        double mu_ph(double p, double h)
        {
            const State s = statePH(p, h);
            return viscosity(1.0 / s.v, s.T).mu;
        }

        double k_ph(double p, double h)
        {
            const State s = statePH(p, h);
            return conductivity(1.0 / s.v, s.T);
        }

        double dvdp_ph(double p, double h) { return statePH(p, h).dvdp; }
        double dvdh_ph(double p, double h) { return statePH(p, h).dvdh; }
        double dTdp_ph(double p, double h) { return statePH(p, h).dTdp; }

        double dmudp_ph(double p, double h)
        {
            const State s = statePH(p, h);
            const Viscosity mu = viscosity(1.0 / s.v, s.T);
            return -mu.drho / (s.v * s.v) * s.dvdp + mu.dT * s.dTdp;
        }

        double dmudh_ph(double p, double h)
        {
            const State s = statePH(p, h);
            const Viscosity mu = viscosity(1.0 / s.v, s.T);
            return -mu.drho / (s.v * s.v) * s.dvdh + mu.dT / s.cp;
        }

        double vL_p(double p) { return saturated(p, false).v; }
        double vV_p(double p) { return saturated(p, true).v; }
        double hL_p(double p) { return saturated(p, false).h; }
        double hV_p(double p) { return saturated(p, true).h; }
        double dhLdp_p(double p) { return saturated(p, false).dhdp; }
        double dhVdp_p(double p) { return saturated(p, true).dhdp; }

    } // namespace IF97
} // namespace CFVTool
