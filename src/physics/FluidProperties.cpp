#include "physics/FluidProperties.hpp"
#include "physics/SteamTables.hpp"

#include <cmath>
#include <limits>

namespace CFVTool
{

    namespace
    {

        constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

        // ---------------------------------------------------------------------- density from pressure

        /** Pressure and its derivative with respect to density. */
        struct Isotherm
        {
            double p, dp;
        };

        /** Density between a (pressure below P) and b (pressure above P). */
        template <typename F>
        double densityBetween(const F &isotherm, double P, double a, double b)
        {
            double rho = 0.5 * (a + b);
            for (int i = 0; i < 200; ++i)
            {
                const Isotherm s = isotherm(rho);
                (s.p < P ? a : b) = rho;
                double next = rho + (P - s.p) / s.dp;
                if (!(next > a && next < b)) // Newton leaves the interval: bisect
                    next = 0.5 * (a + b);
                if (std::fabs(next - rho) <= 1e-14 * b)
                    return next;
                rho = next;
            }
            return rho;
        }

        /**
         * Density of the gas, or NaN if no gas exists at this pressure.
         *
         * Below the critical temperature the isotherm of the gas is concave. Newton's method started
         * from zero density therefore approaches the gas density from below without passing it.
         */
        template <typename F>
        double gasDensity(const F &isotherm, double P, double rhoMax)
        {
            double rho = 0.0;
            Isotherm s = isotherm(rho);
            for (int i = 0; i < 200; ++i)
            {
                const double next = std::min(rho + (P - s.p) / s.dp, rhoMax);
                if (next - rho <= 1e-14 * next)
                    return next;
                s = isotherm(next);
                if (s.p >= P)
                    return densityBetween(isotherm, P, rho, next);
                if (s.dp <= 0.0 || next == rhoMax)
                    return NaN;
                rho = next;
            }
            return rho;
        }

        /** Density of the liquid, or NaN if no liquid exists. The isotherm of the liquid is convex. */
        template <typename F>
        double liquidDensity(const F &isotherm, double P, double rhoMax)
        {
            double rho = rhoMax;
            Isotherm s = isotherm(rho);
            if (s.p < P)
                return NaN;
            for (int i = 0; i < 200; ++i)
            {
                const double next = std::max(rho + (P - s.p) / s.dp, 0.0);
                if (rho - next <= 1e-14 * rho)
                    return next;
                s = isotherm(next);
                if (s.p <= P)
                    return densityBetween(isotherm, P, next, rho);
                if (s.dp <= 0.0)
                    return NaN;
                rho = next;
            }
            return rho;
        }

        // ---------------------------------------------------------------------- CO2: Span and Wagner

        constexpr double R_CO2 = 8.314511984;                       // [J/mol/K]
        constexpr double Tc_CO2 = 304.1282, rhoc_CO2 = 10624.90627; // [K], [mol/m^3]
        constexpr double Tmin_CO2 = 216.592, Tmax_CO2 = 1100.0;     // [K]
        constexpr double rhoMax_CO2 = 3.2 * rhoc_CO2;

        /** Residual Helmholtz energy phi(tau, delta) / RT with its derivatives. */
        struct Residual
        {
            double f = 0, t = 0, d = 0, tt = 0, dd = 0, dt = 0;
        };

        Residual residualCO2(double tau, double delta)
        {
            struct Term
            {
                double a, t;
                int d, p; // p = 0: no exponential
            };
            static constexpr Term terms[] = {
                {0.89875108, 0.25, 1, 0}, {-2.1281985, 1.25, 1, 0}, {-0.06819032, 1.5, 1, 0}, {0.076355306, 0.25, 3, 0}, {0.00022053253, 0.875, 7, 0}, {0.41541823, 2.375, 1, 1}, {0.71335657, 2.0, 2, 1}, {0.00030354234, 2.125, 5, 1}, {-0.36643143, 3.5, 1, 2}, {-0.0014407781, 6.5, 1, 2}, {-0.089166707, 4.75, 4, 2}, {-0.023699887, 12.5, 2, 3}};

            // The derivatives below are multiplied by powers of tau and delta.
            Residual r;
            const double logTau = std::log(tau);
            for (const Term &k : terms)
            {
                const double dp = k.p ? std::pow(delta, k.p) : 0.0;
                const double u = k.d - k.p * dp;
                // Without one factor delta, so that the result stays finite at zero density.
                const double v = k.a * std::pow(delta, k.d - 1) * std::exp(k.t * logTau - dp);
                r.f += v * delta;
                r.t += v * delta * k.t;
                r.tt += v * delta * k.t * (k.t - 1.0);
                r.d += v * u;
                r.dd += v * (u * (u - 1.0) - k.p * k.p * dp);
                r.dt += v * u * k.t;
            }
            return r; // f, tau f_t, f_d, tau^2 f_tt, delta f_dd, tau f_dt
        }

        Isotherm isothermCO2(double T, double rho)
        {
            const Residual r = residualCO2(Tc_CO2 / T, rho / rhoc_CO2);
            const double delta = rho / rhoc_CO2;
            return {rho * R_CO2 * T * (1.0 + delta * r.d), R_CO2 * T * (1.0 + 2.0 * delta * r.d + delta * r.dd)};
        }

        double densityCO2(double T, double P, CO2Phase phase)
        {
            if (!(T > 0.0 && P > 0.0))
                return NaN;
            const auto isotherm = [T](double rho)
            { return isothermCO2(T, rho); };
            const double gas = gasDensity(isotherm, P, rhoMax_CO2);
            if (T > 1.1 * Tc_CO2 || (phase == CO2Phase::Vapour && !std::isnan(gas)))
                return gas;
            const double liquid = liquidDensity(isotherm, P, rhoMax_CO2);
            if (std::isnan(gas) || (phase == CO2Phase::Liquid && !std::isnan(liquid)))
                return liquid;
            if (std::isnan(liquid))
                return gas;
            return co2_sw(T, 1.0 / liquid).g(2) < co2_sw(T, 1.0 / gas).g(2) ? liquid : gas;
        }

        // ---------------------------------------------------------------------- CO2: Duan, Moller and Weare

        /** Compressibility factor and fugacity coefficient of CO2 from Duan, Moller and Weare (1992). */
        struct DuanMollerWeareCO2
        {
            double B, C, D, E, F;
            static constexpr double beta = 1.398, gamma = 2.96e-2;

            explicit DuanMollerWeareCO2(double Tr)
            {
                const double t2 = 1.0 / (Tr * Tr), t3 = t2 / Tr;
                B = 8.99288497e-2 - 4.94783127e-1 * t2 + 4.77922245e-2 * t3;
                C = 1.03808883e-2 - 2.82516861e-2 * t2 + 9.49887563e-2 * t3;
                D = 5.20600880e-4 - 2.93540971e-4 * t2 - 1.77265112e-3 * t3;
                E = -2.51101973e-5 + 8.93353441e-5 * t2 + 7.88998563e-5 * t3;
                F = -1.66727022e-2 * t3;
            }

            /** Z rho and its derivative; equal to Pr/Tr. */
            Isotherm isotherm(double rho) const
            {
                const double r2 = rho * rho, r4 = r2 * r2, g = gamma * r2, e = F * std::exp(-g);
                const double z = 1.0 + B * rho + C * r2 + D * r4 + E * r4 * rho + e * r2 * (beta + g);
                const double dz = B + 2.0 * C * rho + 4.0 * D * r2 * rho + 5.0 * E * r4 +
                                  2.0 * e * rho * (beta + g + g * (1.0 - beta - g));
                return {rho * z, z + rho * dz};
            }

            /** Logarithm of the fugacity coefficient. */
            double logPhi(double rho) const
            {
                const double r2 = rho * rho, r4 = r2 * r2, g = gamma * r2;
                const double z = isotherm(rho).p / rho;
                return z - 1.0 - std::log(z) + B * rho + C * r2 / 2.0 + D * r4 / 4.0 + E * r4 * rho / 5.0 +
                       F / (2.0 * gamma) * (beta + 1.0 - (beta + 1.0 + g) * std::exp(-g));
            }
        };

        double logFugacityCoefficientCO2(double T, double p)
        {
            constexpr double Tc = 304.25, pc = 7.39e6; // [K], [Pa]
            constexpr double rhoMax = 14.0;            // reduced density
            const DuanMollerWeareCO2 eos(T / Tc);
            const auto isotherm = [&eos](double rho)
            { return eos.isotherm(rho); };
            const double P = (p / pc) / (T / Tc);
            const double gas = gasDensity(isotherm, P, rhoMax);
            // This equation still has two phases slightly above the critical temperature.
            if (T > 1.1 * Tc)
                return eos.logPhi(gas);
            // The stable phase has the lowest fugacity. fmin ignores a phase that does not exist.
            return std::fmin(eos.logPhi(gas), eos.logPhi(liquidDensity(isotherm, P, rhoMax)));
        }

        constexpr double M_water = 0.0180153, M_CO2 = 0.04401, M_NaCl = 0.05844; // [kg/mol]

    } // namespace

    // -------------------------------------------------------------------------- pure CO2

    CO2State co2_sw(double T, double V, double N)
    {
        constexpr double R = R_CO2;
        const double tau = Tc_CO2 / T, delta = N / V / rhoc_CO2, rho = N / V;
        const Residual r = residualCO2(tau, delta);

        // Chemical potential of the ideal gas at 1 atm: DIPPR heat capacity, enthalpy of formation
        // and absolute entropy at 298.15 K.
        constexpr double T0 = 298.15, p0 = 101325.0, h0 = -393510.0, s0 = 213.677;
        static constexpr double c1 = 29.37, c2 = 34.54, c3 = 1428.0, c4 = 26.4, c5 = 588.0; // [J/mol/K], [K]
        const auto enthalpy = [](double t)
        { return c1 * t + c2 * c3 / std::tanh(c3 / t) - c4 * c5 * std::tanh(c5 / t); };
        const auto entropy = [](double t)
        {
            return c1 * std::log(t) + c2 * (c3 / t / std::tanh(c3 / t) - std::log(std::sinh(c3 / t))) -
                   c4 * (c5 / t * std::tanh(c5 / t) - std::log(std::cosh(c5 / t)));
        };
        const double h = h0 + enthalpy(T) - enthalpy(T0), s = s0 + entropy(T) - entropy(T0);
        const double a = c3 / T / std::sinh(c3 / T), b = c5 / T / std::cosh(c5 / T);
        const double cp = c1 + c2 * a * a + c4 * b * b;

        const double ideal = R * std::log(R * T * rho / p0); // entropy of compression [J/mol/K]
        const double dpdrho = R * T * (1.0 + 2.0 * delta * r.d + delta * r.dd);
        const double dpdT = rho * R * (1.0 + delta * (r.d - r.dt));

        CO2State S;
        S.g(0) = N * (R * (r.f - r.t) + ideal - s);
        S.g(1) = -rho * R * T * (1.0 + delta * r.d);
        S.g(2) = R * T * (r.f + delta * r.d) + T * ideal + h - T * s;
        S.H(0, 0) = N * (R * r.tt + R - cp) / T;
        S.H(0, 1) = S.H(1, 0) = -dpdT;
        S.H(0, 2) = S.H(2, 0) = R * (r.f - r.t + delta * (r.d - r.dt)) + ideal + R - s;
        S.H(1, 1) = dpdrho * rho / V;
        S.H(1, 2) = S.H(2, 1) = -dpdrho / V;
        S.H(2, 2) = dpdrho / N;
        return S;
    }

    double CO2GasDensity(double T, double p) { return densityCO2(T, p, CO2Phase::Stable); }

    double V_given_TPN(double T, double P, double N, CO2Phase phase) { return N / densityCO2(T, P, phase); }

    double P_given_TVN(double T, double V, double N) { return isothermCO2(T, N / V).p; }

    double h_given_TVN(double T, double V, double N)
    {
        const CO2State S = co2_sw(T, V, N);
        return S.g(2) - T * S.g(0) / N;
    }

    double T_given_hP(double h, double P)
    {
        // The enthalpy of the stable phase rises with T and jumps at the saturation temperature,
        // where the bisection then ends.
        const auto excess = [h, P](double T)
        { return h_given_TVN(T, V_given_TPN(T, P)) - h; };
        double a = Tmin_CO2, b = Tmax_CO2;
        double fa = excess(a), fb = excess(b);
        if (!(fa <= 0.0 && fb >= 0.0))
            return NaN;
        for (int i = 0; i < 200 && b - a > 1e-12 * b; ++i)
        {
            // Secant steps while they shrink the interval well, otherwise bisection.
            double T = i % 3 == 2 ? 0.5 * (a + b) : a - fa * (b - a) / (fb - fa);
            if (!(T > a && T < b))
                T = 0.5 * (a + b);
            const double f = excess(T);
            if (std::fabs(f) <= 1e-9)
                return T;
            (f < 0.0 ? a : b) = T;
            (f < 0.0 ? fa : fb) = f;
        }
        return 0.5 * (a + b);
    }

    // -------------------------------------------------------------------------- CO2 in water and brine

    CO2Solubility DuanSun(double T, double p, double m_salt)
    {
        const double P = p / 1e5; // [bar]

        // Vapour pressure of water [bar]
        constexpr double Pcw = 220.85, Tcw = 647.29;
        const double t = (T - Tcw) / Tcw;
        const double P_water = Pcw * T / Tcw * (1.0 - 38.640844 * std::pow(-t, 1.9) + t * (5.8948420 + t * (59.876516 + t * (26.654627 + t * 10.637097))));
        if (P <= P_water)
            return {0.0, 0.0};
        const double y_CO2 = (P - P_water) / P;

        // Duan and Sun, equation 7
        const auto parameter = [T, P](const double (&c)[11])
        {
            const double s = 630.0 - T;
            return c[0] + c[1] * T + c[2] / T + c[3] * T * T + c[4] / s + c[5] * P + c[6] * P * std::log(T) +
                   c[7] * P / T + c[8] * P / s + c[9] * P * P / (s * s) + c[10] * T * std::log(P);
        };
        static constexpr double cMu[] = {28.9447706, -0.0354581768, -4770.67077, 1.02782768e-5, 33.8126098, 9.04037140e-3,
                                         -1.14934031e-3, -0.307405726, -0.0907301486, 9.32713393e-4, 0.0};
        static constexpr double cLambda[] = {-0.411370585, 6.07632013e-4, 97.5347708, 0.0, 0.0, 0.0,
                                             0.0, -0.0237622469, 0.0170656236, 0.0, 1.41335834e-5};
        static constexpr double cZeta[] = {3.36389723e-4, -1.98298980e-5, 0.0, 0.0, 0.0, 0.0,
                                           0.0, 2.12220830e-3, -5.24873303e-3, 0.0, 0.0};
        const double logGamma = m_salt * (2.0 * parameter(cLambda) + parameter(cZeta) * m_salt);

        return {y_CO2 * P / std::exp(parameter(cMu) - logFugacityCoefficientCO2(T, p) + logGamma), y_CO2};
    }

    LiquidDensity DuanLiquidDensity(double T, double p, double x_CO2, double x_salt)
    {
        const double P = p / 1e6;                     // [MPa]
        const double V1 = IF97::v_pT(P, T) * M_water; // [m^3/mol] pure water
        const double rho_water = M_water / V1;
        const double A1 = 0.38384020e-3 * T * T - 0.55953850 * T + 0.30429268e3 - 0.72044305e5 / T + 0.63003388e7 / (T * T);
        const double A2 = -0.57709332e-5 * T * T + 0.82764653e-2 * T - 0.43813556e1 + 0.10144907e4 / T - 0.86777045e5 / (T * T);
        const double V_CO2 = V1 * (1.0 + A1 + A2 * P); // [m^3/mol] apparent volume of dissolved CO2

        // Brine without CO2
        const double x_water = 1.0 - x_salt - x_CO2;
        const double M_brine = (x_water * M_water + x_salt * M_NaCl) / (x_water + x_salt); // [kg/mol]
        double rho_brine = rho_water;
        if (x_salt != 0.0)
        {
            const double S = x_salt * M_NaCl / (x_water * M_water + x_salt * M_NaCl); // mass fraction
            const double t = T - 273.15;                                              // [degC]
            rho_brine += S * 1000.0 * (0.668 + 0.44 * S + 1e-6 * (300.0 * P - 2400.0 * P * S + t * (80.0 + 3.0 * t - 3300.0 * S - 13.0 * P + 47.0 * P * S)));
        }

        const double V = (1.0 - x_CO2) * M_brine / rho_brine + x_CO2 * V_CO2;
        return {((1.0 - x_CO2) * M_brine + x_CO2 * M_CO2) / V, rho_brine};
    }

    LiquidViscosity ViscosityCO2brine(double T, double p, double x_CO2, double m_salt)
    {
        const double m_CO2 = DuanSun(T, p, 0.0).m_CO2;
        const double x_eq = m_CO2 / (m_CO2 + 1.0 / M_water); // at saturation in pure water

        LiquidViscosity mu;
        mu.mu_water = IF97::mu_pT(p / 1e6, T);
        const double A = -0.21319213 + T * (0.13651589e-2 - T * 0.12191756e-5);
        const double B = 0.69161945e-1 + T * (-0.27292263e-3 + T * 0.20852448e-6);
        const double C = -0.25988855e-2 + T * 0.77989227e-5;
        mu.mu_brine = mu.mu_water * std::exp(m_salt * (A + m_salt * (B + m_salt * C)));
        mu.mu = mu.mu_brine * (x_CO2 == 0.0 ? 1.0 : 1.0 + (0.2531 - 4.069e-3 * (T - 273.15)) * x_CO2 / x_eq);
        return mu;
    }

    LiquidViscosity ViscosityCO2Water(double T, double p, double x_CO2) { return ViscosityCO2brine(T, p, x_CO2, 0.0); }

    // -------------------------------------------------------------------------- nitrogen

    double JacobsenStewart_N2(double p, double T)
    {
        static constexpr double R = 0.0820562, lambda = 0.0056; // [L atm/mol/K], [L^2/mol^2]
        constexpr double rhoMax = 45.0;                         // [mol/L]
        const double t1 = 1.0 / T, t2 = t1 * t1, t3 = t2 * t1, t4 = t2 * t2;
        // p = sum c_k rho^k + exp(-lambda rho^2) sum e_k rho^k, in atm and mol/L
        const double c[] = {
            0.0, R * T,
            0.136097243686983e-2 * T + 0.107028500555504 * std::sqrt(T) - 0.243926251659031e1 + 0.341240789637052e2 * t1 - 0.422956791527436e4 * t2,
            0.105277159433708e-3 * T - 0.111355267180312e-1 + 0.142748464727047e-3 * t1 + 0.179621096187021e5 * t2,
            0.751267113751007e-7 * T + 0.231737284741220e-2 - 0.509008258448481 * t1,
            0.488523311385766e-4,
            -0.112001704676209e-2 * t1 - 0.678366343173806 * t2,
            0.742796115735318e-4 * t1,
            -0.110400310752087e-5 * t1 + 0.341309483327025e-3 * t2,
            -0.166216790652177e-5 * t2};
        const double e[] = {// for rho^3, rho^5, ... rho^13
                            -0.164616585853003e5 * t2 - 0.119724198386865e6 * t3,
                            -0.948085610750225e2 * t2 + 0.554879602331972e5 * t4,
                            -0.174677685666810 * t2 - 0.256709963280944e1 * t3,
                            -0.404528219006087e-3 * t2 - 0.257279422571519 * t4,
                            -0.121204517440575e-6 * t2 + 0.104690038752288e-4 * t3,
                            -0.529499586313775e-9 * t2 - 0.774723053052639e-8 * t3 + 0.610368224362452e-7 * t4};
        const auto isotherm = [&c, &e](double rho)
        {
            Isotherm s{0.0, 0.0};
            for (int k = 9; k >= 0; --k)
            {
                s.dp = s.dp * rho + s.p;
                s.p = s.p * rho + c[k];
            }
            const double r2 = rho * rho, expo = std::exp(-lambda * r2);
            double power = r2 * rho * expo; // rho^k exp(-lambda rho^2)
            for (int i = 0; i < 6; ++i)
            {
                s.p += e[i] * power;
                s.dp += rho > 0.0 ? e[i] * power * ((3 + 2 * i) / rho - 2.0 * lambda * rho) : 0.0;
                power *= r2;
            }
            return s;
        };
        const double P = p / 101325.0; // [atm]
        if (!(T > 0.0 && P > 0.0))
            return NaN;
        const double gas = gasDensity(isotherm, P, rhoMax);
        return 1000.0 * (std::isnan(gas) ? liquidDensity(isotherm, P, rhoMax) : gas);
    }

    double N2viscosity(double p, double T)
    {
        const double delta = JacobsenStewart_N2(p, T) / 11183.9, tau = 126.192 / T;

        // Dilute gas
        const double x = std::log(T / 98.94);
        const double omega = std::exp(0.431 + x * (-0.4623 + x * (0.08406 + x * (0.005341 - x * 0.00331))));
        const double dilute = 0.0266958 * std::sqrt(28.01348 * T) / (0.3656 * 0.3656 * omega);

        const double d2 = delta * delta, d10 = d2 * d2 * d2 * d2 * d2;
        const double residual = 10.72 * std::pow(tau, 0.1) * d2 +
                                0.03989 * std::pow(tau, 0.25) * d10 * std::exp(-delta) +
                                0.001208 * std::pow(tau, 3.2) * d10 * d2 * std::exp(-delta) -
                                7.402 * std::pow(tau, 0.9) * d2 * std::exp(-d2) +
                                4.620 * std::pow(tau, 0.3) * delta * std::exp(-d2 * delta);
        return 1e-6 * (dilute + residual);
    }

} // namespace CFVTool
