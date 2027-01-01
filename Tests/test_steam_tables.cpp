// Water and steam properties. The reference values are the check values in the IAPWS-IF97
// releases (IF97 and its supplementary releases for region 3) unless stated otherwise.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "physics/SteamTables.hpp"

#include <cmath>
#include <vector>

using namespace CFVTool;

namespace
{

    /** The published values have nine digits, so rounding alone gives errors up to 5e-9. */
    void expectRelative(double value, double reference, double tolerance = 5e-9)
    {
        EXPECT_NEAR(value / reference, 1.0, tolerance) << value << " instead of " << reference;
    }

    template <typename F>
    double slope(const F &f, double x, double dx)
    {
        return (f(x + dx) - f(x - dx)) / (2.0 * dx);
    }

} // namespace

TEST(SteamTables, VolumeAndEnthalpyOfPressureAndTemperature)
{
    // Region 1: liquid, region 2: steam
    expectRelative(IF97::v_pT(3.0, 300.0), 0.100215168e-2);
    expectRelative(IF97::v_pT(80.0, 300.0), 0.971180894e-3);
    expectRelative(IF97::v_pT(3.0, 500.0), 0.120241800e-2);
    expectRelative(IF97::h_pT(3.0, 300.0), 0.115331273e3);
    expectRelative(IF97::h_pT(3.0, 500.0), 0.975542239e3);
    expectRelative(IF97::v_pT(0.0035, 300.0), 0.394913866e2);
    expectRelative(IF97::v_pT(30.0, 700.0), 0.542946619e-2);
    expectRelative(IF97::h_pT(0.0035, 700.0), 0.333568375e4);
    expectRelative(IF97::h_pT(30.0, 700.0), 0.263149474e4);
    // Region 3: the equation for the enthalpy takes the density. rho = 500 kg/m^3 at this point.
    expectRelative(IF97::h_pT(25.5837018, 650.0), 1863.43019, 1e-4);
}

TEST(SteamTables, VolumeInAllSubregionsNearTheCriticalPoint)
{
    struct Point
    {
        double p, T, v;
    };
    const std::vector<Point> points = {
        {50.0, 630.0, 1.470853100e-3},
        {80.0, 670.0, 1.503831359e-3}, // 3a
        {50.0, 710.0, 2.204728587e-3},
        {80.0, 750.0, 1.973692940e-3}, // 3b
        {20.0, 630.0, 1.761696406e-3},
        {30.0, 650.0, 1.819560617e-3}, // 3c
        {26.0, 656.0, 2.245587720e-3},
        {30.0, 670.0, 2.506897702e-3}, // 3d
        {26.0, 661.0, 2.970225962e-3},
        {30.0, 675.0, 3.004627086e-3}, // 3e
        {26.0, 671.0, 5.019029401e-3},
        {30.0, 690.0, 4.656470142e-3}, // 3f
        {23.6, 649.0, 2.163198378e-3},
        {24.0, 650.0, 2.166044161e-3}, // 3g
        {23.6, 652.0, 2.651081407e-3},
        {24.0, 654.0, 2.967802335e-3}, // 3h
        {23.6, 653.0, 3.273916816e-3},
        {24.0, 655.0, 3.550329864e-3}, // 3i
        {23.5, 655.0, 4.545001142e-3},
        {24.0, 660.0, 5.100267704e-3}, // 3j
        {23.0, 660.0, 6.109525997e-3},
        {24.0, 670.0, 6.427325645e-3}, // 3k
        {22.6, 646.0, 2.117860851e-3},
        {23.0, 646.0, 2.062374674e-3}, // 3l
        {22.6, 648.6, 2.533063780e-3},
        {22.8, 649.3, 2.572971781e-3}, // 3m
        {22.6, 649.0, 2.923432711e-3},
        {22.8, 649.7, 2.913311494e-3}, // 3n
        {22.6, 649.1, 3.131208996e-3},
        {22.8, 649.9, 3.221160278e-3}, // 3o
        {22.6, 649.4, 3.715596186e-3},
        {22.8, 650.2, 3.664754790e-3}, // 3p
        {21.1, 640.0, 1.970999272e-3},
        {21.8, 643.0, 2.043919161e-3}, // 3q
        {21.1, 644.0, 5.251009921e-3},
        {21.8, 648.0, 5.256844741e-3}, // 3r
        {19.1, 635.0, 1.932829079e-3},
        {20.0, 638.0, 1.985387227e-3}, // 3s
        {17.0, 626.0, 8.483262001e-3},
        {20.0, 640.0, 6.227528101e-3}, // 3t
        {21.5, 644.6, 2.268366647e-3},
        {22.0, 646.1, 2.296350553e-3}, // 3u
        {22.5, 648.6, 2.832373260e-3},
        {22.3, 647.9, 2.811424405e-3}, // 3v
        {22.15, 647.5, 3.694032281e-3},
        {22.3, 648.1, 3.622226305e-3}, // 3w
        {22.11, 648.0, 4.528072649e-3},
        {22.3, 649.0, 4.556905799e-3}, // 3x
        {22.0, 646.84, 2.698354719e-3},
        {22.064, 647.05, 2.717655648e-3}, // 3y
        {22.0, 646.89, 3.798732962e-3},
        {22.064, 647.15, 3.701940010e-3}, // 3z
    };
    for (const Point &x : points)
    {
        SCOPED_TRACE(testing::Message() << x.p << " MPa, " << x.T << " K");
        expectRelative(IF97::v_pT(x.p, x.T), x.v);
    }
}

TEST(SteamTables, SaturationLine)
{
    expectRelative(IF97::psat_T(300.0), 0.353658941e-2);
    expectRelative(IF97::psat_T(500.0), 0.263889776e1);
    expectRelative(IF97::psat_T(600.0), 0.123443146e2);
    expectRelative(IF97::Tsat_p(0.1), 372.755919);
    expectRelative(IF97::Tsat_p(1.0), 453.035632);
    expectRelative(IF97::Tsat_p(10.0), 584.149488);
    for (double p : {0.001, 0.1, 5.0, 16.0, 18.0, 21.0, 21.8})
    {
        SCOPED_TRACE(p);
        EXPECT_LT(IF97::vL_p(p), IF97::vV_p(p));
        EXPECT_LT(IF97::hL_p(p), IF97::hV_p(p));
        // Clausius-Clapeyron connects the slope with the jumps of volume and enthalpy.
        const double T = IF97::Tsat_p(p);
        const double expected = 1000.0 * T * (IF97::vV_p(p) - IF97::vL_p(p)) / (IF97::hV_p(p) - IF97::hL_p(p));
        expectRelative(IF97::dTsatdpsat_p(p), expected, 2e-3);
    }
}

TEST(SteamTables, TemperatureAndVolumeOfPressureAndEnthalpy)
{
    expectRelative(IF97::T_ph(3.0, 500.0), 391.798509); // region 1
    expectRelative(IF97::T_ph(80.0, 1500.0), 611.041229);
    expectRelative(IF97::T_ph(0.001, 3000.0), 534.433241); // 2a
    expectRelative(IF97::T_ph(3.0, 4000.0), 1010.77577);
    expectRelative(IF97::T_ph(5.0, 3500.0), 801.299102); // 2b
    expectRelative(IF97::T_ph(25.0, 3500.0), 875.279054);
    expectRelative(IF97::T_ph(40.0, 2700.0), 743.056411); // 2c
    expectRelative(IF97::T_ph(60.0, 3200.0), 882.756860);
    expectRelative(IF97::T_ph(20.0, 1700.0), 629.3083892); // 3a
    expectRelative(IF97::T_ph(100.0, 2100.0), 733.6163014);
    expectRelative(IF97::T_ph(20.0, 2500.0), 641.8418053); // 3b
    expectRelative(IF97::T_ph(100.0, 2700.0), 842.0460876);
    expectRelative(IF97::v_ph(20.0, 1700.0), 1.749903962e-3); // 3a
    expectRelative(IF97::v_ph(50.0, 2000.0), 1.908139035e-3);
    expectRelative(IF97::v_ph(20.0, 2500.0), 6.670547043e-3); // 3b
    expectRelative(IF97::v_ph(100.0, 2700.0), 2.404234998e-3);

    // Half liquid, half vapour, below and above the pressure where region 3 begins
    for (double p : {1.0, 19.0})
    {
        const double h = 0.5 * (IF97::hL_p(p) + IF97::hV_p(p));
        expectRelative(IF97::T_ph(p, h), IF97::Tsat_p(p), 1e-12);
        expectRelative(IF97::v_ph(p, h), 0.5 * (IF97::vL_p(p) + IF97::vV_p(p)), 1e-12);
        EXPECT_TRUE(std::isinf(IF97::cp_ph(p, h)));
    }
}

TEST(SteamTables, TransportProperties)
{
    // Water and steam at 1 atm, IAPWS tables
    EXPECT_NEAR(IF97::mu_pT(0.101325, 298.15), 890.0e-6, 0.3e-6);
    EXPECT_NEAR(IF97::k_pT(0.101325, 298.15), 0.607, 0.001);
    EXPECT_NEAR(IF97::mu_pT(0.1, 873.15), 32.6e-6, 0.1e-6);
    EXPECT_NEAR(IF97::k_pT(0.1, 873.15), 0.0799, 0.0005);
    for (double T : {350.0, 500.0, 900.0})
    {
        const double h = IF97::h_pT(8.0, T);
        // T(p, h) is accurate to 0.025 K.
        expectRelative(IF97::mu_ph(8.0, h), IF97::mu_pT(8.0, T), 3e-4);
        expectRelative(IF97::k_ph(8.0, h), IF97::k_pT(8.0, T), 3e-4);
    }
}

TEST(SteamTables, DerivativesMatchFiniteDifferences)
{
    struct Point
    {
        double p, h, tolerance;
    };
    // Single phase: the derivatives come from the fundamental equation and T(p,h) from a fit,
    // so they agree less well. The two last points are mixtures in regions 1/2 and 3.
    const std::vector<Point> points = {{10.0, 800.0, 5e-3}, {1.0, 3200.0, 5e-3}, {50.0, 2000.0, 2e-2}, {1.0, 1500.0, 1e-5}, {18.0, 2000.0, 1e-3}};
    for (const Point &x : points)
    {
        SCOPED_TRACE(testing::Message() << x.p << " MPa, " << x.h << " kJ/kg");
        const double p = x.p, h = x.h, dp = 1e-3 * p, dh = 1e-3 * h;
        const auto alongP = [&](double (*f)(double, double))
        { return slope([&](double q)
                       { return f(q, h); }, p, dp); };
        const auto alongH = [&](double (*f)(double, double))
        { return slope([&](double q)
                       { return f(p, q); }, h, dh); };
        expectRelative(IF97::dvdh_ph(p, h), alongH(IF97::v_ph), x.tolerance);
        expectRelative(IF97::dvdp_ph(p, h), alongP(IF97::v_ph), x.tolerance);
        expectRelative(IF97::dTdp_ph(p, h), alongP(IF97::T_ph), 2.0 * x.tolerance);
        expectRelative(IF97::dmudh_ph(p, h), alongH(IF97::mu_ph), x.tolerance);
        expectRelative(IF97::dmudp_ph(p, h), alongP(IF97::mu_ph), x.tolerance);
        if (std::isfinite(IF97::cp_ph(p, h)))
            expectRelative(1.0 / IF97::cp_ph(p, h), alongH(IF97::T_ph), x.tolerance);
    }
    for (double p : {1.0, 10.0, 18.0})
    {
        expectRelative(IF97::dTsatdpsat_p(p), slope(IF97::Tsat_p, p, 1e-4 * p), 1e-6);
        expectRelative(IF97::dhLdp_p(p), slope(IF97::hL_p, p, 1e-4 * p), 1e-3);
        expectRelative(IF97::dhVdp_p(p), slope(IF97::hV_p, p, 1e-4 * p), 1e-3);
    }
}

TEST(SteamTables, OutsideTheRangeIsNaN)
{
    EXPECT_TRUE(std::isnan(IF97::v_pT(1.0, 270.0)));
    EXPECT_TRUE(std::isnan(IF97::h_pT(1.0, 1100.0)));
    EXPECT_TRUE(std::isnan(IF97::v_pT(101.0, 500.0)));
    EXPECT_TRUE(std::isnan(IF97::mu_pT(1e-4, 500.0)));
    EXPECT_TRUE(std::isnan(IF97::Tsat_p(22.1)));
    EXPECT_TRUE(std::isnan(IF97::dTsatdpsat_p(22.1)));
    EXPECT_TRUE(std::isnan(IF97::psat_T(650.0)));
    EXPECT_TRUE(std::isnan(IF97::hL_p(22.1)));
    EXPECT_TRUE(std::isnan(IF97::T_ph(1.0, 5000.0)));
    EXPECT_TRUE(std::isnan(IF97::dvdp_ph(1.0, -10.0)));
    EXPECT_TRUE(std::isnan(IF97::k_ph(200.0, 1000.0)));
}

TEST(SteamTables, WorkOnFields)
{
    const MeshStructure m = createMesh2D(3, 2, 1.0, 1.0).MS;
    const CellVariable p = createCellVariable(m, 10.0), T = createCellVariable(m, 400.0);
    const CellVariable mu = celleval(IF97::mu_pT, p, T);
    EXPECT_DOUBLE_EQ(interiorValues(mu)(2, 1), IF97::mu_pT(10.0, 400.0));
}
