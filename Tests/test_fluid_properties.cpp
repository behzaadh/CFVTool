// CO2, CO2-brine and nitrogen. Reference values marked CoolProp come from CoolProp, which uses
// more accurate equations of state.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "physics/FluidProperties.hpp"
#include "physics/SteamTables.hpp"

#include <cmath>
#include <vector>

using namespace CFVTool;

namespace
{

    void expectRelative(double value, double reference, double tolerance)
    {
        EXPECT_NEAR(value / reference, 1.0, tolerance) << value << " instead of " << reference;
    }

    struct Point
    {
        double T, p, c;
    };

} // namespace

TEST(FluidProperties, CO2DensityMatchesCoolProp)
{
    // Gas, liquid, supercritical
    for (const Point &x : std::vector<Point>{{300.0, 1e6, 422.165}, {280.0, 6e6, 20556.3}, {310.0, 1e7, 15582.3}, {350.0, 2e7, 13955.4}, {450.0, 5e7, 14228.6}})
    {
        SCOPED_TRACE(testing::Message() << x.T << " K, " << x.p << " Pa");
        expectRelative(CO2GasDensity(x.T, x.p), x.c, 3e-3);
    }
}

TEST(FluidProperties, CO2DensityGivesBackThePressure)
{
    for (double T = 220.0; T < 420.0; T += 1.7)
    {
        for (double p = 1e5; p < 1e8; p *= 1.21)
        {
            const double V = V_given_TPN(T, p, 2.0);
            ASSERT_FALSE(std::isnan(V)) << T << " K, " << p << " Pa";
            ASSERT_NEAR(P_given_TVN(T, V, 2.0) / p, 1.0, 1e-9) << T << " K, " << p << " Pa";
        }
    }
}

TEST(FluidProperties, CO2PhaseSelection)
{
    // At 280 K the saturation pressure is 4.16 MPa. Close to it, both phases can exist.
    const double T = 280.0;
    for (double p : {4.0e6, 4.3e6})
    {
        const double gas = V_given_TPN(T, p, 1.0, CO2Phase::Vapour), liquid = V_given_TPN(T, p, 1.0, CO2Phase::Liquid);
        EXPECT_GT(gas, 3.0 * liquid);
        EXPECT_DOUBLE_EQ(V_given_TPN(T, p), p < 4.16e6 ? gas : liquid);
    }
    // Far from saturation only one phase exists, and all choices give it.
    EXPECT_DOUBLE_EQ(V_given_TPN(T, 2e7, 1.0, CO2Phase::Vapour), V_given_TPN(T, 2e7));
    EXPECT_NEAR(V_given_TPN(T, 1e5, 1.0, CO2Phase::Liquid) / V_given_TPN(T, 1e5), 1.0, 1e-9);
}

TEST(FluidProperties, CO2DerivativesMatchFiniteDifferences)
{
    const Eigen::Vector3d x(320.0, 3e-4, 2.0);
    const CO2State s = co2_sw(x(0), x(1), x(2));
    for (int i = 0; i < 3; ++i)
    {
        Eigen::Vector3d up = x, down = x;
        up(i) *= 1.0 + 1e-5;
        down(i) *= 1.0 - 1e-5;
        const Eigen::Vector3d numerical = (co2_sw(up(0), up(1), up(2)).g - co2_sw(down(0), down(1), down(2)).g) / (2e-5 * x(i));
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_NEAR(numerical(j) / s.H(j, i), 1.0, 1e-7) << i << j;
            EXPECT_DOUBLE_EQ(s.H(j, i), s.H(i, j));
        }
    }
    EXPECT_DOUBLE_EQ(P_given_TVN(x(0), x(1), x(2)), -s.g(1));
}

TEST(FluidProperties, CO2TemperatureFromEnthalpy)
{
    for (const Point &x : std::vector<Point>{{250.0, 1e5, 0}, {260.0, 5e6, 0}, {300.0, 6e6, 0}, {320.0, 9e6, 0}, {800.0, 5e7, 0}})
        EXPECT_NEAR(T_given_hP(h_given_TVN(x.T, V_given_TPN(x.T, x.p)), x.p), x.T, 1e-7);

    // Between liquid and gas the temperature is the saturation temperature (CoolProp: 267.60 K).
    const double p = 3e6, hL = h_given_TVN(267.0, V_given_TPN(267.0, p)), hV = h_given_TVN(268.0, V_given_TPN(268.0, p));
    EXPECT_GT(hV - hL, 8000.0);
    EXPECT_NEAR(T_given_hP(0.7 * hL + 0.3 * hV, p), 267.60, 0.05);
    EXPECT_NEAR(T_given_hP(0.3 * hL + 0.7 * hV, p), 267.60, 0.05);
    EXPECT_TRUE(std::isnan(T_given_hP(0.0, p)));
}

TEST(FluidProperties, CO2Solubility)
{
    // Values of MATLAB DuanSun.m [mol/kg]
    expectRelative(DuanSun(290.0, 1e6, 0.0).m_CO2, 0.38897783167684813, 1e-9);
    expectRelative(DuanSun(323.15, 1e7, 1.0).m_CO2, 0.92264108362977215, 1e-9);
    expectRelative(DuanSun(373.15, 5e7, 4.0).m_CO2, 0.78562009647055786, 1e-9);
    expectRelative(DuanSun(373.15, 5e7, 4.0).y_CO2, 0.99796082316062218, 1e-12);

    // Salt lowers the solubility, pressure raises it, also where CO2 condenses.
    double previous = 0.0;
    for (double p = 1e6; p < 1e8; p *= 1.1)
    {
        const double m = DuanSun(300.0, p).m_CO2;
        EXPECT_GT(m, previous);
        EXPECT_LT(DuanSun(300.0, p, 2.0).m_CO2, m);
        previous = m;
    }
    // No CO2 below the vapour pressure of water
    EXPECT_EQ(DuanSun(450.0, 5e5).m_CO2, 0.0);
    EXPECT_EQ(DuanSun(450.0, 5e5).y_CO2, 0.0);
    // Just above the critical temperature, where the solver is most sensitive
    for (double T = 304.0; T < 312.0; T += 0.13)
        for (double p = 7e6; p < 1e7; p += 3e4)
            ASSERT_TRUE(std::isfinite(DuanSun(T, p).m_CO2)) << T << " K, " << p << " Pa";
}

TEST(FluidProperties, LiquidDensity)
{
    // Without salt and CO2 this is pure water. With CO2: value of MATLAB DuanLiquidDensity.m.
    expectRelative(DuanLiquidDensity(300.0, 2e7, 0.0).rho, 1.0 / IF97::v_pT(20.0, 300.0), 1e-12);
    expectRelative(DuanLiquidDensity(350.0, 9e7, 0.03).rho, 1024.7186267159925, 1e-12);

    // Brine at 25 degC and 10 MPa with 1, 3 and 5 mol/kg NaCl. CoolProp:
    // 1036.2, 1105.7 and 1166.3 kg/m^3. MATLAB gives 1051.1, 1129.6 and 1188.3.
    const double rho[] = {1036.2, 1105.7, 1166.3}, m[] = {1.0, 3.0, 5.0};
    for (int i = 0; i < 3; ++i)
    {
        const LiquidDensity d = DuanLiquidDensity(298.15, 1e7, 0.0, m[i] / (m[i] + 1.0 / 0.0180153));
        EXPECT_NEAR(d.rho, rho[i], 5.0);
        EXPECT_NEAR(d.rho, d.rho_brine, 1e-9);
    }
    // The formula for brine ends in the one for water when the salt disappears.
    expectRelative(DuanLiquidDensity(350.0, 2e7, 0.02, 1e-12).rho, DuanLiquidDensity(350.0, 2e7, 0.02).rho, 1e-9);
}

TEST(FluidProperties, LiquidViscosity)
{
    const LiquidViscosity water = ViscosityCO2Water(323.0, 1e7, 0.0);
    EXPECT_DOUBLE_EQ(water.mu, IF97::mu_pT(10.0, 323.0));
    EXPECT_DOUBLE_EQ(water.mu, water.mu_brine);
    // Value of MATLAB ViscosityCO2brine.m
    const LiquidViscosity brine = ViscosityCO2brine(353.0, 1e7, 0.01, 1.0);
    expectRelative(brine.mu, 0.0003826642305408, 1e-9);
    expectRelative(brine.mu_water, 0.00035737104192823453, 1e-9);
    expectRelative(brine.mu_brine, 0.00040122473321876982, 1e-9);
}

TEST(FluidProperties, NitrogenMatchesCoolProp)
{
    for (const Point &x : std::vector<Point>{{300.0, 1e5, 40.0978}, {300.0, 1e7, 3988.27}, {300.0, 3e7, 10522.8}, {200.0, 1e7, 7119.41}, {400.0, 1e8, 17064.2}})
    {
        SCOPED_TRACE(testing::Message() << x.T << " K, " << x.p << " Pa");
        expectRelative(JacobsenStewart_N2(x.p, x.T), x.c, 2e-3);
    }
    // Check values of Lemmon and Jacobsen: 17.8771 uPa.s at 300 K without pressure and 20.7430
    // at 300 K and 5 mol/L. The density is set through the pressure.
    expectRelative(N2viscosity(1.0, 300.0), 17.8771e-6, 1e-5);
    double low = 1e7, high = 2e7;
    for (int i = 0; i < 60; ++i)
        (JacobsenStewart_N2(0.5 * (low + high), 300.0) < 5000.0 ? low : high) = 0.5 * (low + high);
    expectRelative(N2viscosity(low, 300.0), 20.7430e-6, 1e-5);
}
