// Random permeability fields.
#include <gtest/gtest.h>

#include "cfvtool.h"

#include <cmath>
#include <stdexcept>

using namespace CFVTool;

TEST(RandomField, MatchesTheConvolutionFormula)
{
    // MATLAB field2d: perm = exp(mu + c * ifft2(fft2(s*Z) .* fft2(F))), written out as a sum.
    const int nx = 7, ny = 5;
    const double k = 2e-12, V_dp = 0.7, clx = 0.2, cly = 0.4;
    MatrixXd Z(nx, ny);
    for (Eigen::Index i = 0; i < Z.size(); ++i)
        Z.data()[i] = 2.0 * std::sin(13.0 * i + 1.0);

    const double s = -std::log(1.0 - V_dp);
    const double factor = 2.0 / std::sqrt(std::acos(-1.0)) / std::sqrt(nx * ny * clx * cly);
    const MatrixXd field = field2d(Z, k, V_dp, clx, cly);
    for (int j = 0; j < ny; ++j)
    {
        for (int i = 0; i < nx; ++i)
        {
            double sum = 0.0;
            for (int b = 0; b < ny; ++b)
            {
                for (int a = 0; a < nx; ++a)
                {
                    const double x = ((i - a + nx) % nx) / (nx - 1.0) - 0.5;
                    const double y = ((j - b + ny) % ny) / (ny - 1.0) - 0.5;
                    sum += s * Z(a, b) * std::exp(-(x * x / (clx * clx / 2.0) + y * y / (cly * cly / 2.0)));
                }
            }
            const double expected = std::exp(std::log(k) - s * s / 2.0 + factor * sum);
            EXPECT_NEAR(field(i, j) / expected, 1.0, 1e-12);
        }
    }
}

TEST(RandomField, HasTheRequestedMeanAndSpread)
{
    const double k = 1e-12, V_dp = 0.5;
    double mean = 0.0, logMean = 0.0, logSquare = 0.0;
    const int samples = 20;
    for (int seed = 1; seed <= samples; ++seed)
    {
        const MatrixXd field = field2d(60, 60, k, V_dp, 0.05, 0.05, seed);
        EXPECT_GT(field.minCoeff(), 0.0);
        mean += field.mean() / k / samples;
        logMean += field.array().log().mean() / samples;
        logSquare += field.array().log().square().mean() / samples;
    }
    EXPECT_NEAR(mean, 1.0, 0.05);
    EXPECT_NEAR(std::sqrt(logSquare - logMean * logMean), std::log(2.0), 0.03);
}

TEST(RandomField, SeedSelectsTheField)
{
    const MatrixXd a = field2d(12, 9, 1e-12, 0.6, 0.1, 0.2, 3);
    EXPECT_TRUE(a == field2d(12, 9, 1e-12, 0.6, 0.1, 0.2, 3));
    EXPECT_FALSE(a.isApprox(field2d(12, 9, 1e-12, 0.6, 0.1, 0.2, 4), 1e-3));
}

TEST(RandomField, EdgeCases)
{
    EXPECT_TRUE(field2d(4, 3, 5e-13, 0.0, 0.1, 0.1).isApproxToConstant(5e-13, 1e-12));
    EXPECT_TRUE(field2d(10, 1, 1e-12, 0.5, 0.1, 0.1).allFinite());
    EXPECT_THROW(field2d(0, 3, 1e-12, 0.5, 0.1, 0.1), std::invalid_argument);
    EXPECT_THROW(field2d(4, 3, 0.0, 0.5, 0.1, 0.1), std::invalid_argument);
    EXPECT_THROW(field2d(4, 3, 1e-12, 1.0, 0.1, 0.1), std::invalid_argument);
    EXPECT_THROW(field2d(4, 3, 1e-12, 0.5, 0.0, 0.1), std::invalid_argument);
}
