// Relative permeability and capillary pressure curves.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "test_helpers.hpp"

#include <cmath>
#include <functional>

using namespace CFVTool;

namespace
{

    const double kPi = std::acos(-1.0);

    double slope(const std::function<double(double)> &f, double x)
    {
        const double h = 1e-6;
        return (f(x + h) - f(x - h)) / (2.0 * h);
    }

} // namespace

TEST(RelativePermeability, EndPointsAndContinuity)
{
    const double krw0 = 0.3, kro0 = 0.76, sor = 0.12, swc = 0.09;
    EXPECT_DOUBLE_EQ(krw(swc, krw0, sor, swc, 2.4), 0.0);
    EXPECT_NEAR(krw(1.0 - sor, krw0, sor, swc, 2.4), krw0, 1e-14);
    EXPECT_NEAR(krw(1.0 - sor + 1e-12, krw0, sor, swc, 2.4), krw0, 1e-10);
    EXPECT_DOUBLE_EQ(krw(1.0, krw0, sor, swc, 2.4), 1.0);

    EXPECT_NEAR(kro(swc, kro0, sor, swc, 2.0), kro0, 1e-14);
    EXPECT_NEAR(kro(swc - 1e-12, kro0, sor, swc, 2.0), kro0, 1e-10);
    EXPECT_DOUBLE_EQ(kro(1.0 - sor, kro0, sor, swc, 2.0), 0.0);
    EXPECT_DOUBLE_EQ(kro(0.0, kro0, sor, swc, 2.0), 1.0);

    // Halfway through the mobile range the normalized saturation is 1/2.
    const double half = 0.5 * (swc + 1.0 - sor);
    EXPECT_NEAR(krw(half, krw0, sor, swc, 2.0), krw0 / 4.0, 1e-14);
    EXPECT_NEAR(kro(half, kro0, sor, swc, 3.0), kro0 / 8.0, 1e-14);
}

TEST(RelativePermeability, DerivativesMatchFiniteDifferences)
{
    for (double sw : {0.02, 0.05, 0.15, 0.4, 0.7, 0.85, 0.9, 0.97})
    { // all three branches
        SCOPED_TRACE(sw);
        EXPECT_NEAR(dkrwdsw(sw, 0.3, 0.12, 0.09, 2.4),
                    slope([](double s)
                          { return krw(s, 0.3, 0.12, 0.09, 2.4); }, sw),
                    1e-7);
        EXPECT_NEAR(dkrodsw(sw, 0.76, 0.12, 0.09, 2.0),
                    slope([](double s)
                          { return kro(s, 0.76, 0.12, 0.09, 2.0); }, sw),
                    1e-7);
    }
}

TEST(RelativePermeability, ZeroResidualSaturationsGiveFiniteValues)
{
    for (double sw : {-0.1, 0.0, 0.5, 1.0, 1.1})
    {
        SCOPED_TRACE(sw);
        for (double v : {krw(sw, 1.0, 0.0, 0.0, 2.0), kro(sw, 0.8, 0.0, 0.0, 2.0),
                         dkrwdsw(sw, 1.0, 0.0, 0.0, 2.0), dkrodsw(sw, 0.8, 0.0, 0.0, 2.0)})
        {
            EXPECT_TRUE(std::isfinite(v));
        }
    }
}

TEST(CapillaryPressure, DrainageCurve)
{
    const double pce = 2e3, swc = 0.09, labda = 2.4, pcMax = 1e7;
    const auto pc = [&](double s)
    { return pc_drain(s, pce, swc, labda); };

    EXPECT_NEAR(pc(1.0), pce, 1e-9);
    EXPECT_NEAR(pc(swc + (1.0 - swc) / 4.0), pce * std::pow(4.0, 1.0 / labda), 1e-8);
    EXPECT_DOUBLE_EQ(pc(0.0), pcMax);
    EXPECT_NEAR(pc(1e-12) / pcMax, 1.0, 1e-8);
    for (double s = 0.0; s < 0.995; s += 0.005)
        EXPECT_GT(pc(s), pc(s + 0.005));

    for (double s : {0.15, 0.3, 0.6, 0.95})
    {
        EXPECT_NEAR(dpc_drain(s, pce, swc, labda) / slope(pc, s), 1.0, 1e-6);
    }

    // Below the join the reported slope is constant; the curve itself has no jump there.
    const double frozen = dpc_drain(0.01, pce, swc, labda);
    double lo = swc, hi = 0.15;
    for (int i = 0; i < 60; ++i)
    {
        const double mid = 0.5 * (lo + hi);
        (dpc_drain(mid, pce, swc, labda) == frozen ? lo : hi) = mid;
    }
    EXPECT_GT(lo, swc);
    const double eps = (lo - swc) * 1e-6;
    EXPECT_NEAR(pc(lo - eps) / pc(lo + eps), 1.0, 1e-5);
}

TEST(CapillaryPressure, ImbibitionCurve)
{
    const double pce = 2e3, swc = 0.09, sor = 0.12, labda = 2.4, b = 0.7;
    // Fully water-wet: drainage curve. Fully oil-wet: mirrored curve with opposite sign.
    EXPECT_NEAR(pc_imb(0.4, pce, swc, sor, 0.0, labda, b), pc_drain(0.4, pce, swc, labda), 1e-9);
    EXPECT_NEAR(pc_imb(0.4, pce, swc, sor, kPi, labda, b), -pc_drain(0.6, pce, sor, labda), 1e-9);

    for (double degrees : {40.0, 90.0, 130.0})
    {
        SCOPED_TRACE(degrees);
        const double teta = degrees * kPi / 180.0;
        const auto pc = [&](double s)
        { return pc_imb(s, pce, swc, sor, teta, labda, b); };
        for (double s : {0.2, 0.5, 0.8})
        {
            EXPECT_NEAR(dpc_imb(s, pce, swc, sor, teta, labda, b) / slope(pc, s), 1.0, 1e-6);
        }
        // Holds while the zero lies on the power-law part of both curves.
        EXPECT_NEAR(pc(sw_zero_pc_imb(swc, sor, teta, labda, b)) / pce, 0.0, 1e-10);
    }
    EXPECT_NEAR(sw_zero_pc_imb(swc, sor, kPi, labda, b), swc, 1e-12);
    EXPECT_NEAR(sw_zero_pc_imb(swc, sor, 0.0, labda, b), 1.0 - sor, 1e-12);
}

TEST(TwoPhaseFlow, ParametersMayBeFields)
{
    // Wettability SF blends two rock types, as in the MATLAB examples.
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto sw = scrambledFaces(c.mesh, 0.0, 1.0);
        const auto SF = scrambledFaces(c.mesh, 0.0, 1.0) * 0.5;
        const auto krw0 = 0.3 * SF + 1.0 * (1 - SF);
        const auto sor = 0.1 * SF + 0.12 * (1 - SF);
        const auto kr = funceval(krw, sw, krw0, sor, 0.09, 2.4);
        for (Eigen::Index i = 0; i < kr.Xvalue.size(); ++i)
        {
            EXPECT_DOUBLE_EQ(kr.Xvalue.data()[i],
                             krw(sw.Xvalue.data()[i], krw0.Xvalue.data()[i], sor.Xvalue.data()[i], 0.09, 2.4));
        }
    }
}
