// Operator checks against exact results on every mesh geometry, with non-uniform cells.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "internal/GridGeometry.hpp"
#include "internal/SparseAssembly.hpp"
#include "test_helpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace CFVTool;

namespace
{

    /** Solve steady conduction in the radial direction and compare with \p exact(r). */
    double radialConductionError(const MeshStructure &m, const std::function<double(double)> &exact)
    {
        auto BC = createBC(m);
        const int n = m.Dims[0];
        setDirichlet(BC.Left, exact(m.Facecenters.X(0)));
        setDirichlet(BC.Right, exact(m.Facecenters.X(n)));
        auto bc = boundaryCondition(BC);
        SpMat M = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0));
        MatrixXd T = interiorValues(solvePDE(m, M, std::get<1>(bc)));

        double error = 0.0;
        for (Eigen::Index c = 0; c < T.size(); ++c)
        {
            error = std::max(error, std::fabs(T.data()[c] - exact(m.Cellcenters.X(c % n))));
        }
        return error;
    }

} // namespace

// ---------------------------------------------------------------------------
// Steady conduction with a known radial profile
// ---------------------------------------------------------------------------
TEST(Geometry, RadialConductionMatchesExactProfile)
{
    VectorXd r = VectorXd::LinSpaced(41, 1.0, 4.0);
    VectorXd y = VectorXd::LinSpaced(4, 0.5, 1.5);
    VectorXd z = VectorXd::LinSpaced(4, 0.0, 1.0);

    auto cylinder = [](double x)
    { return 1.0 - std::log(x) / std::log(4.0); };
    auto sphere = [](double x)
    { return (1.0 / x - 0.25) / 0.75; };

    EXPECT_LT(radialConductionError(createMeshCylindrical1D(r).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshCylindrical2D(r, y).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshRadial2D(r, y).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshCylindrical3D(r, y, z).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshSpherical1D(r).MS, sphere), 2e-3);
    EXPECT_LT(radialConductionError(createMeshSpherical3D(r, y, z).MS, sphere), 2e-3);
}

TEST(Geometry, LinearProfileIsExactOnNonUniformCartesianMeshes)
{
    for (const auto &c : allMeshes())
    {
        if (c.name.rfind("Cartesian", 0) != 0)
            continue;
        SCOPED_TRACE(c.name);
        EXPECT_LT(radialConductionError(c.mesh, [](double x)
                                        { return 2.0 - 3.0 * x; }),
                  1e-12);
    }
}

// The angular terms: phi = theta has gradient 1/r and phi = theta^2 has Laplacian 2/r^2.
TEST(Geometry, AngularDerivativesUseArcLength)
{
    VectorXd r = faces(0.5, {0.5, 0.5, 0.5});
    VectorXd t = VectorXd::LinSpaced(6, 0.0, 1.0);
    auto m = createMeshRadial2D(r, t).MS;
    auto phi = createCellVariable(m, 0.0);
    for (int j = 0; j < 7; ++j)
        phi.Value.col(j).setConstant(std::pow((j - 0.5) * 0.2, 2));

    const VectorXd laplacian = diffusionTerm(createFaceVariable(m, 1.0)) * flat(phi);
    const auto grad = gradientTerm(phi);
    for (int i = 0; i < 3; ++i)
    {
        const double rp = m.Cellcenters.X(i);
        EXPECT_NEAR(grad.Yvalue(i, 2), 2.0 * 0.4 / rp, 1e-12);
        EXPECT_NEAR(laplacian(i + 1 + 5 * 3), 2.0 / (rp * rp), 1e-12);
    }
}

// ---------------------------------------------------------------------------
// Divergence
// ---------------------------------------------------------------------------
TEST(Geometry, DivergenceOfRadialPositionVector)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        auto F = createFaceVariable(c.mesh, 0.0);
        for (int i = 0; i <= c.mesh.Dims[0]; ++i)
            F.Xvalue.row(i).setConstant(c.mesh.Facecenters.X(i));
        const VectorXd div = divergenceTerm(F);

        const bool sphere = c.name.rfind("Spherical", 0) == 0;
        const bool flatMesh = c.name.rfind("Cartesian", 0) == 0;
        const double expected = flatMesh ? 1.0 : sphere ? 3.0
                                                        : 2.0;
        // Spherical 3D uses the midpoint volume r_P^2 dr, which is second-order accurate.
        const double tolerance = c.name == "Spherical3D" ? 0.05 : 1e-12;
        for (Eigen::Index i = 0; i < div.size(); ++i)
        {
            if (div(i) != 0.0)
                EXPECT_NEAR(div(i), expected, tolerance);
        }
        EXPECT_EQ((div.array() != 0.0).count(), interiorValues(createCellVariable(c.mesh, 1.0)).size());
    }
}

// ---------------------------------------------------------------------------
// Matrix operators must equal the divergence of the flux they represent
// ---------------------------------------------------------------------------
TEST(Geometry, MatrixOperatorsEqualDivergenceOfTheirFlux)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto phi = scrambledCells(c.mesh, 0.5, 2.0);
        const auto D = scrambledFaces(c.mesh, 0.1, 3.0);
        const auto u = scrambledFaces(c.mesh, -1.0, 1.0);
        const VectorXd x = flat(phi);

        EXPECT_LT(maxError(diffusionTerm(D) * x, divergenceTerm(D * gradientTerm(phi))), 1e-9);
        EXPECT_LT(maxError(convectionTerm(u) * x, divergenceTerm(u * linearMean(phi))), 1e-10);
        EXPECT_LT(maxError(convectionUpwindTerm(u) * x, divergenceTerm(u * upwindMean(phi, u))), 1e-10);

        auto tvd = convectionTvdTerm(u, phi, "VanLeer");
        const VectorXd left = std::get<0>(tvd) * x - std::get<1>(tvd);
        EXPECT_LT(maxError(left, divergenceTerm(u * tvdMean(phi, u, "VanLeer"))), 1e-10);
        EXPECT_GT(std::get<1>(tvd).cwiseAbs().maxCoeff(), 1e-3); // the correction is active
    }
}

// ---------------------------------------------------------------------------
// TVD reconstruction
// ---------------------------------------------------------------------------
TEST(Geometry, TvdMeanIsExactForLinearFieldInBothDirections)
{
    VectorXd f = VectorXd::LinSpaced(7, 0.0, 6.0);
    auto m = createMesh3D(f, f, f).MS;
    for (int axis = 0; axis < 3; ++axis)
    {
        auto phi = createCellVariable(m, 0.0);
        for (int k = 0; k < 8; ++k)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i < 8; ++i)
                    phi.Value(i + 8 * (j + 8 * k), 0) = (axis == 0 ? i : axis == 1 ? j
                                                                                   : k) -
                                                        0.5;

        for (double velocity : {1.0, -1.0})
        {
            SCOPED_TRACE("axis " + std::to_string(axis) + " velocity " + std::to_string(velocity));
            const auto face = tvdMean(phi, createFaceVariable(m, velocity), "SUPERBEE");
            // Face 2 along the axis lies at coordinate 2.
            EXPECT_NEAR(axis == 0 ? face.Xvalue(2, 0) : axis == 1 ? face.Yvalue(0, 2)
                                                                  : face.Zvalue(0, 12),
                        2.0, 1e-12);
        }
    }
}

TEST(Geometry, TvdIsSymmetricUnderFlowReversal)
{
    const int N = 9;
    auto m = createMesh1D(N, 1.0).MS;
    auto phi = scrambledCells(m, 0.0, 1.0);
    auto mirrored = phi;
    mirrored.Value = phi.Value.colwise().reverse();

    const VectorXd forward = convectionTvdRHS(createFaceVariable(m, 1.0), phi, "SUPERBEE");
    const VectorXd backward = convectionTvdRHS(createFaceVariable(m, -1.0), mirrored, "SUPERBEE");
    EXPECT_LT(maxError(forward, backward.reverse()), 1e-12);
    EXPECT_GT(forward.cwiseAbs().maxCoeff(), 1e-3);
}

// ---------------------------------------------------------------------------
// Ghost cells
// ---------------------------------------------------------------------------
TEST(Geometry, ConstantFieldHasNoBoundaryArtefacts)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto phi = createCellVariable(c.mesh, 2.0);
        for (const auto &f : {arithmeticMean(phi), harmonicMean(phi), geometricMean(phi), linearMean(phi)})
        {
            for (const MatrixXd *v : {&f.Xvalue, &f.Yvalue, &f.Zvalue})
            {
                for (Eigen::Index i = 0; i < v->size(); ++i)
                    EXPECT_NEAR(v->data()[i], 2.0, 1e-12);
            }
        }
        const auto grad = gradientTerm(phi);
        EXPECT_LT(grad.Xvalue.cwiseAbs().maxCoeff(), 1e-12);
        EXPECT_LT(divergenceTerm(grad).cwiseAbs().maxCoeff(), 1e-10);
    }
}

// Rebuilding ghosts from the interior of a solution must give the ghosts that were solved for.
TEST(Geometry, GhostCellsAgreeWithBoundaryConditionMatrix)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        auto BC = createBC(c.mesh);
        int seed = 10;
        for (sBC *s : sides(BC))
        { // Robin data that varies along each side
            scramble(s->A, 0.5, 1.0, seed++);
            scramble(s->B, 0.5, 1.0, seed++);
            scramble(s->C, -1.0, 1.0, seed++);
        }
        for (sBC *s : {&BC.Left, &BC.Bottom, &BC.Back})
            s->A *= -1.0; // outward normal

        auto bc = boundaryCondition(BC);
        SpMat M = std::get<0>(bc) + linearSourceTerm(c.mesh, 1.0);
        VectorXd rhs = std::get<1>(bc) + constantSourceTerm(scrambledCells(c.mesh, 1.0, 2.0));
        const auto phi = solvePDE(c.mesh, M, rhs);

        const auto rebuilt = createCellVariable(c.mesh, interiorValues(phi), &BC);
        EXPECT_LT((rebuilt.Value - phi.Value).cwiseAbs().maxCoeff(), 1e-10);
    }
}

TEST(Geometry, PeriodicBoundariesWrapInEveryDirection)
{
    VectorXd f = VectorXd::LinSpaced(6, 0.5, 1.5);
    for (const auto &m : {createMesh1D(f).MS, createMesh2D(f, f).MS, createMesh3D(f, f, f).MS})
    {
        for (int axis = 0; axis < rankOf(m); ++axis)
        {
            SCOPED_TRACE("rank " + std::to_string(rankOf(m)) + " axis " + std::to_string(axis));
            auto BC = createBC(m);
            auto s = sides(BC);
            s[2 * axis]->Periodic = s[2 * axis + 1]->Periodic = true;

            auto bc = boundaryCondition(BC);
            SpMat M = std::get<0>(bc) + linearSourceTerm(m, 1.0) - diffusionTerm(createFaceVariable(m, 0.1));
            VectorXd rhs = std::get<1>(bc) + constantSourceTerm(scrambledCells(m, 1.0, 2.0));
            const auto phi = solvePDE(m, M, rhs);
            // Ghost values equal the wrapped interior values on a uniform mesh.
            const auto rebuilt = createCellVariable(m, interiorValues(phi), &BC);
            EXPECT_LT((rebuilt.Value - phi.Value).cwiseAbs().maxCoeff(), 1e-10);
        }
    }
}

// ---------------------------------------------------------------------------
// Storage and mesh construction
// ---------------------------------------------------------------------------
TEST(Geometry, PaddedAndInteriorArraysRoundTrip)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto phi = scrambledCells(c.mesh, 0.0, 1.0);
        EXPECT_EQ(createCellVariable(c.mesh, phi.Value).Value, phi.Value);
        const MatrixXd interior = interiorValues(phi);
        EXPECT_EQ(interiorValues(createCellVariable(c.mesh, interior)), interior);
    }
    EXPECT_THROW(createCellVariable(createMesh1D(5, 1.0).MS, MatrixXd::Ones(4, 1)), std::invalid_argument);
}

TEST(Geometry, ExplicitStepUpdatesEveryCell)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto old = createCellVariable(c.mesh, 1.0);
        const auto phi = solveExplicitPDE(old, 0.5, constantSourceTerm(c.mesh, 4.0), createBC(c.mesh));
        EXPECT_LT((interiorValues(phi).array() - 3.0).abs().maxCoeff(), 1e-12);
    }
}

TEST(Geometry, TwoDimensionalMeshWithOneRow)
{
    auto m = createMesh2D(8, 1, 1.0, 1.0).MS;
    EXPECT_LT(radialConductionError(m, [](double x)
                                    { return 1.0 - x; }),
              1e-12);
}

TEST(Geometry, CylindricalMeshLimitsTheAngleNotTheHeight)
{
    auto m = createMeshCylindrical3D(3, 4, 5, 1.0, 7.0, 10.0).MS;
    EXPECT_NEAR(m.Facecenters.Y(4), 2.0 * std::acos(-1.0), 1e-12);
    EXPECT_NEAR(m.Facecenters.Z(5), 10.0, 1e-12);
}

// The operators fill their matrix directly. The result has to be what Eigen builds from triplets.
TEST(StencilMatrix, MatchesAssemblyFromTriplets)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const internal::GridGeometry g(c.mesh);
        const std::array<Eigen::Index, 3> offsets{{-1, 0, 1}};
        const auto coefficients = [](int i, int j, int k)
        {
            // Some exact zeros, which must not be stored.
            return std::array<double, 3>{{double(i % 2), 1.0 + i + 10.0 * j + 100.0 * k, double(j % 2)}};
        };
        const SpMat direct = internal::stencilMatrix(g, offsets, coefficients);

        std::vector<Eigen::Triplet<double>> triplets;
        g.forEachCell([&](int i, int j, int k)
                      {
            const int row = static_cast<int>(g.cell(i, j, k));
            const auto values = coefficients(i, j, k);
            for (int p = 0; p < 3; ++p)
                internal::addTriplet(triplets, row, row + static_cast<int>(offsets[p]), values[p]); });
        const int size = static_cast<int>(g.paddedSize());
        const SpMat expected = internal::fromTriplets(size, size, triplets);

        EXPECT_TRUE(direct.isCompressed());
        ASSERT_EQ(direct.nonZeros(), expected.nonZeros());
        EXPECT_TRUE(std::equal(direct.outerIndexPtr(), direct.outerIndexPtr() + size + 1, expected.outerIndexPtr()));
        EXPECT_TRUE(std::equal(direct.innerIndexPtr(), direct.innerIndexPtr() + direct.nonZeros(), expected.innerIndexPtr()));
        EXPECT_TRUE(std::equal(direct.valuePtr(), direct.valuePtr() + direct.nonZeros(), expected.valuePtr()));
    }
}

// Release builds do not check array indices, so a wrong size would silently use other memory.
TEST(BoundarySizes, WrongSizesAreRejectedOnEverySide)
{
    for (const auto &c : allMeshes())
    {
        const auto good = createBC(c.mesh);
        EXPECT_NO_THROW(boundaryCondition(good)) << c.name;

        sBC BoundaryCondition::*const sides[] = {&BoundaryCondition::Left, &BoundaryCondition::Right,
                                                 &BoundaryCondition::Bottom, &BoundaryCondition::Top,
                                                 &BoundaryCondition::Back, &BoundaryCondition::Front};
        MatrixXd sBC::*const arrays[] = {&sBC::A, &sBC::B, &sBC::C};
        for (int side = 0; side < 2 * rankOf(c.mesh); ++side)
        {
            for (int array = 0; array < 3; ++array)
            {
                SCOPED_TRACE(c.name + " side " + std::to_string(side) + " array " + std::to_string(array));
                auto BC = good;
                MatrixXd &m = BC.*sides[side].*arrays[array];
                const MatrixXd tooLong = MatrixXd::Ones(m.rows() + 1, m.cols());
                for (const MatrixXd &wrong : {tooLong, MatrixXd()})
                {
                    m = wrong;
                    EXPECT_THROW(boundaryCondition(BC), std::invalid_argument);
                    EXPECT_THROW(createCellVariable(c.mesh, 1.0, &BC), std::invalid_argument);
                }
            }
        }
    }
}

TEST(FluxLimiterName, IgnoresCaseAndRejectsUnknownNames)
{
    // At r = 0.4: MinMod gives 0.4 and SUPERBEE 0.8.
    EXPECT_DOUBLE_EQ(fluxLimiter("minmod")(0.4), 0.4);
    EXPECT_DOUBLE_EQ(fluxLimiter("MinMod")(0.4), 0.4);
    EXPECT_DOUBLE_EQ(fluxLimiter("Superbee")(0.4), 0.8);
    EXPECT_DOUBLE_EQ(fluxLimiter()(0.4), 0.8);
    EXPECT_THROW(fluxLimiter("Superbe"), std::invalid_argument);
    EXPECT_THROW(fluxLimiter(""), std::invalid_argument);

    const auto m = createMesh1D(5, 1.0).MS;
    EXPECT_THROW(convectionTvdTerm(createFaceVariable(m, 1.0), createCellVariable(m, 1.0), "Superbe"),
                 std::invalid_argument);
}

TEST(FluxLimiterName, OspreAndSmartFollowTheirFormulas)
{
    const auto ospre = fluxLimiter("ospre");
    EXPECT_DOUBLE_EQ(ospre(0.0), 0.0);
    EXPECT_DOUBLE_EQ(ospre(1.0), 1.0);
    EXPECT_DOUBLE_EQ(ospre(2.0), 9.0 / 7.0);

    const auto smart = fluxLimiter("smart");
    EXPECT_DOUBLE_EQ(smart(-1.0), 0.0);
    EXPECT_DOUBLE_EQ(smart(0.1), 0.4);  // 4 r
    EXPECT_DOUBLE_EQ(smart(1.0), 1.0);  // 0.75 + 0.25 r
    EXPECT_DOUBLE_EQ(smart(10.0), 2.0); // upper bound
}

const char *const limiterNames[] = {"SUPERBEE", "MinMod", "VanLeer", "VanAlbada1", "VanAlbada2", "MUSCL", "Koren", "QUICK",
                                    "UMIST", "CHARM", "HCUS", "HQUICK", "Osher", "Sweby", "ospre", "smart"};

// With psi = 2 the face has the value of the downstream cell, so a larger value overshoots.
TEST(FluxLimiter, FaceValuesStayBetweenTheCells)
{
    for (const char *name : limiterNames)
    {
        SCOPED_TRACE(name);
        const auto psi = fluxLimiter(name);
        EXPECT_DOUBLE_EQ(psi(1.0), 1.0);
        for (double r = 0.0; r < 100.0; r += 0.01)
        {
            ASSERT_GE(psi(r), 0.0) << "r = " << r;
            ASSERT_LE(psi(r), 2.0) << "r = " << r;
        }
    }
}

TEST(FluxLimiter, MovingStepDoesNotOvershoot)
{
    const int N = 50;
    const auto m = createMesh1D(N, 1.0).MS;
    auto BC = createBC(m);
    BC.Left.Periodic = true;
    BC.Right.Periodic = true;
    const auto [Mbc, RHSbc] = boundaryCondition(BC);
    const auto u = createFaceVariable(m, 1.0);
    MatrixXd step = MatrixXd::Zero(N, 1);
    step.col(0).segment(10, 15).setOnes();

    for (const char *name : limiterNames)
    {
        SCOPED_TRACE(name);
        auto phi = createCellVariable(m, step, &BC);
        for (int n = 0; n < 60; ++n)
        {
            const auto [Mt, RHSt] = transientTerm(phi, 0.002);
            for (int k = 0; k < 8; ++k)
            {
                const auto [Mconv, RHSconv] = convectionTvdTerm(u, phi, name);
                phi = solvePDE(m, Mt + Mconv + Mbc, RHSt + RHSconv + RHSbc);
            }
        }
        EXPECT_GT(interiorValues(phi).minCoeff(), -1e-4);
        EXPECT_LT(interiorValues(phi).maxCoeff(), 1.0 + 1e-4);
    }
}

// Error of the face values for the cell averages of sin(2 pi x), where the profile is monotone.
TEST(FluxLimiter, KorenIsThirdOrderAccurate)
{
    const double k = 2.0 * std::acos(-1.0);
    const auto error = [&](int N)
    {
        const double dx = 1.0 / N;
        const auto m = createMesh1D(N, 1.0).MS;
        MatrixXd average(N, 1);
        for (int i = 0; i < N; ++i)
            average(i, 0) = (std::cos(k * i * dx) - std::cos(k * (i + 1) * dx)) / (k * dx);
        const auto face = tvdMean(createCellVariable(m, average), createFaceVariable(m, 1.0), "Koren");
        double largest = 0.0;
        for (int i = 2; i < N; ++i)
        {
            if (std::fabs(std::cos(k * i * dx)) > 0.6)
                largest = std::max(largest, std::fabs(face.Xvalue(i, 0) - std::sin(k * i * dx)));
        }
        return largest;
    };
    EXPECT_NEAR(std::log2(error(40) / error(80)), 3.0, 0.1);
}

// The published formulas of HCUS and HQUICK have a denominator that is zero at r = -2 and r = -3.
TEST(FluxLimiter, HcusAndHquickAreZeroForNegativeRatios)
{
    for (const char *name : {"HCUS", "HQUICK"})
    {
        SCOPED_TRACE(name);
        const auto psi = fluxLimiter(name);
        for (double r : {-4.0, -3.0, -2.0, -1.0, 0.0})
        {
            EXPECT_EQ(psi(r), 0.0) << "r = " << r;
        }
        EXPECT_DOUBLE_EQ(psi(1.0), 1.0);
    }

    // The cell values 0, 2, 1 give the ratio -2, and 0, 3, 2 give -3.
    const auto m = createMesh1D(3, 3.0).MS;
    const auto u = createFaceVariable(m, 1.0);
    EXPECT_TRUE(convectionTvdRHS(u, createCellVariable(m, Eigen::Vector3d(0, 2, 1)), "HCUS").allFinite());
    EXPECT_TRUE(convectionTvdRHS(u, createCellVariable(m, Eigen::Vector3d(0, 3, 2)), "HQUICK").allFinite());
}
