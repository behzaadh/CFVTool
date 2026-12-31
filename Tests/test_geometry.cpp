// Operator checks against exact results on every mesh geometry, with non-uniform cells.
#include <gtest/gtest.h>

#include "cfvtool.h"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace CFVTool;

namespace {

VectorXd faces(double start, const std::vector<double>& widths)
{
    VectorXd f(widths.size() + 1);
    f(0) = start;
    for (std::size_t i = 0; i < widths.size(); ++i) f(i + 1) = f(i) + widths[i];
    return f;
}

struct NamedMesh
{
    std::string   name;
    MeshStructure mesh;
};

int rankOf(const MeshStructure& m) { return static_cast<int>(m.Dimension); }

/** One small non-uniform mesh per geometry. The radius starts away from the axis. */
std::vector<NamedMesh> allMeshes()
{
    VectorXd r = faces(0.5, {0.1, 0.25, 0.15, 0.3, 0.2, 0.1});
    VectorXd y = faces(0.4, {0.2, 0.1, 0.3, 0.15, 0.2});
    VectorXd z = faces(0.0, {0.3, 0.2, 0.4, 0.1});
    return {{"Cartesian1D", createMesh1D(r).MS},
            {"Cylindrical1D", createMeshCylindrical1D(r).MS},
            {"Spherical1D", createMeshSpherical1D(r).MS},
            {"Cartesian2D", createMesh2D(r, y).MS},
            {"Cylindrical2D", createMeshCylindrical2D(r, y).MS},
            {"Radial2D", createMeshRadial2D(r, y).MS},
            {"Cartesian3D", createMesh3D(r, y, z).MS},
            {"Cylindrical3D", createMeshCylindrical3D(r, y, z).MS},
            {"Spherical3D", createMeshSpherical3D(r, y, z).MS}};
}

/** Reproducible values in [lo, hi] without structure. */
void scramble(MatrixXd& m, double lo, double hi, int seed)
{
    for (Eigen::Index i = 0; i < m.size(); ++i) {
        const double s = std::sin(12.9898 * (i + 1) + 78.233 * seed) * 43758.5453;
        m.data()[i]    = lo + (hi - lo) * (s - std::floor(s));
    }
}

FaceVariable scrambledFaces(const MeshStructure& m, double lo, double hi)
{
    FaceVariable f = createFaceVariable(m, 0.0);
    scramble(f.Xvalue, lo, hi, 1);
    scramble(f.Yvalue, lo, hi, 2);
    scramble(f.Zvalue, lo, hi, 3);
    return f;
}

CellVariable scrambledCells(const MeshStructure& m, double lo, double hi)
{
    CellVariable c = createCellVariable(m, 1.0);
    scramble(c.Value, lo, hi, 4);
    return c;
}

VectorXd flat(const CellVariable& c) { return VectorXd::Map(c.Value.data(), c.Value.size()); }

FaceVariable multiply(FaceVariable a, const FaceVariable& b)
{
    a.Xvalue.array() *= b.Xvalue.array();
    a.Yvalue.array() *= b.Yvalue.array();
    a.Zvalue.array() *= b.Zvalue.array();
    return a;
}

double maxError(const VectorXd& a, const VectorXd& b) { return (a - b).cwiseAbs().maxCoeff(); }

std::vector<sBC*> sides(BoundaryCondition& BC)
{
    std::vector<sBC*> s = {&BC.Left, &BC.Right};
    if (rankOf(BC.Domain) > 1) s.insert(s.end(), {&BC.Bottom, &BC.Top});
    if (rankOf(BC.Domain) > 2) s.insert(s.end(), {&BC.Back, &BC.Front});
    return s;
}

void setDirichlet(sBC& side, double value)
{
    side.A.setZero();
    side.B.setOnes();
    side.C.setConstant(value);
}

/** Solve steady conduction in the radial direction and compare with \p exact(r). */
double radialConductionError(const MeshStructure& m, const std::function<double(double)>& exact)
{
    auto         BC = createBC(m);
    const int    n  = m.Dims[0];
    setDirichlet(BC.Left, exact(m.Facecenters.X(0)));
    setDirichlet(BC.Right, exact(m.Facecenters.X(n)));
    auto     bc = boundaryCondition(BC);
    SpMat    M  = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0));
    MatrixXd T  = interiorValues(solvePDE(m, M, std::get<1>(bc)));

    double error = 0.0;
    for (Eigen::Index c = 0; c < T.size(); ++c) {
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

    auto cylinder = [](double x) { return 1.0 - std::log(x) / std::log(4.0); };
    auto sphere   = [](double x) { return (1.0 / x - 0.25) / 0.75; };

    EXPECT_LT(radialConductionError(createMeshCylindrical1D(r).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshCylindrical2D(r, y).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshRadial2D(r, y).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshCylindrical3D(r, y, z).MS, cylinder), 1e-3);
    EXPECT_LT(radialConductionError(createMeshSpherical1D(r).MS, sphere), 2e-3);
    EXPECT_LT(radialConductionError(createMeshSpherical3D(r, y, z).MS, sphere), 2e-3);
}

TEST(Geometry, LinearProfileIsExactOnNonUniformCartesianMeshes)
{
    for (const auto& c : allMeshes()) {
        if (c.name.rfind("Cartesian", 0) != 0) continue;
        SCOPED_TRACE(c.name);
        EXPECT_LT(radialConductionError(c.mesh, [](double x) { return 2.0 - 3.0 * x; }), 1e-12);
    }
}

// The angular terms: phi = theta has gradient 1/r and phi = theta^2 has Laplacian 2/r^2.
TEST(Geometry, AngularDerivativesUseArcLength)
{
    VectorXd r = faces(0.5, {0.5, 0.5, 0.5});
    VectorXd t = VectorXd::LinSpaced(6, 0.0, 1.0);
    auto     m = createMeshRadial2D(r, t).MS;
    auto     phi = createCellVariable(m, 0.0);
    for (int j = 0; j < 7; ++j) phi.Value.col(j).setConstant(std::pow((j - 0.5) * 0.2, 2));

    const VectorXd laplacian = diffusionTerm(createFaceVariable(m, 1.0)) * flat(phi);
    const auto     grad      = gradientTerm(phi);
    for (int i = 0; i < 3; ++i) {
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
    for (const auto& c : allMeshes()) {
        SCOPED_TRACE(c.name);
        auto F = createFaceVariable(c.mesh, 0.0);
        for (int i = 0; i <= c.mesh.Dims[0]; ++i) F.Xvalue.row(i).setConstant(c.mesh.Facecenters.X(i));
        const VectorXd div = divergenceTerm(F);

        const bool   sphere   = c.name.rfind("Spherical", 0) == 0;
        const bool   flatMesh = c.name.rfind("Cartesian", 0) == 0;
        const double expected = flatMesh ? 1.0 : sphere ? 3.0 : 2.0;
        // Spherical 3D uses the midpoint volume r_P^2 dr, which is second-order accurate.
        const double tolerance = c.name == "Spherical3D" ? 0.05 : 1e-12;
        for (Eigen::Index i = 0; i < div.size(); ++i) {
            if (div(i) != 0.0) EXPECT_NEAR(div(i), expected, tolerance);
        }
        EXPECT_EQ((div.array() != 0.0).count(), interiorValues(createCellVariable(c.mesh, 1.0)).size());
    }
}

// ---------------------------------------------------------------------------
// Matrix operators must equal the divergence of the flux they represent
// ---------------------------------------------------------------------------
TEST(Geometry, MatrixOperatorsEqualDivergenceOfTheirFlux)
{
    for (const auto& c : allMeshes()) {
        SCOPED_TRACE(c.name);
        const auto     phi = scrambledCells(c.mesh, 0.5, 2.0);
        const auto     D   = scrambledFaces(c.mesh, 0.1, 3.0);
        const auto     u   = scrambledFaces(c.mesh, -1.0, 1.0);
        const VectorXd x   = flat(phi);

        EXPECT_LT(maxError(diffusionTerm(D) * x, divergenceTerm(multiply(D, gradientTerm(phi)))), 1e-9);
        EXPECT_LT(maxError(convectionTerm(u) * x, divergenceTerm(multiply(u, linearMean(phi)))), 1e-10);
        EXPECT_LT(maxError(convectionUpwindTerm(u) * x, divergenceTerm(multiply(u, upwindMean(phi, u)))), 1e-10);

        auto           tvd  = convectionTvdTerm(u, phi, "VanLeer");
        const VectorXd left = std::get<0>(tvd) * x - std::get<1>(tvd);
        EXPECT_LT(maxError(left, divergenceTerm(multiply(u, tvdMean(phi, u, "VanLeer")))), 1e-10);
        EXPECT_GT(std::get<1>(tvd).cwiseAbs().maxCoeff(), 1e-3); // the correction is active
    }
}

// ---------------------------------------------------------------------------
// TVD reconstruction
// ---------------------------------------------------------------------------
TEST(Geometry, TvdMeanIsExactForLinearFieldInBothDirections)
{
    VectorXd f = VectorXd::LinSpaced(7, 0.0, 6.0);
    auto     m = createMesh3D(f, f, f).MS;
    for (int axis = 0; axis < 3; ++axis) {
        auto phi = createCellVariable(m, 0.0);
        for (int k = 0; k < 8; ++k)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i < 8; ++i)
                    phi.Value(i + 8 * (j + 8 * k), 0) = (axis == 0 ? i : axis == 1 ? j : k) - 0.5;

        for (double velocity : {1.0, -1.0}) {
            SCOPED_TRACE("axis " + std::to_string(axis) + " velocity " + std::to_string(velocity));
            const auto face = tvdMean(phi, createFaceVariable(m, velocity), "SUPERBEE");
            // Face 2 along the axis lies at coordinate 2.
            EXPECT_NEAR(axis == 0 ? face.Xvalue(2, 0) : axis == 1 ? face.Yvalue(0, 2) : face.Zvalue(0, 12),
                        2.0, 1e-12);
        }
    }
}

TEST(Geometry, TvdIsSymmetricUnderFlowReversal)
{
    const int N   = 9;
    auto      m   = createMesh1D(N, 1.0).MS;
    auto      phi = scrambledCells(m, 0.0, 1.0);
    auto      mirrored = phi;
    mirrored.Value     = phi.Value.colwise().reverse();

    const VectorXd forward  = convectionTvdRHS(createFaceVariable(m, 1.0), phi, "SUPERBEE");
    const VectorXd backward = convectionTvdRHS(createFaceVariable(m, -1.0), mirrored, "SUPERBEE");
    EXPECT_LT(maxError(forward, backward.reverse()), 1e-12);
    EXPECT_GT(forward.cwiseAbs().maxCoeff(), 1e-3);
}

// ---------------------------------------------------------------------------
// Ghost cells
// ---------------------------------------------------------------------------
TEST(Geometry, ConstantFieldHasNoBoundaryArtefacts)
{
    for (const auto& c : allMeshes()) {
        SCOPED_TRACE(c.name);
        const auto phi = createCellVariable(c.mesh, 2.0);
        for (const auto& f : {arithmeticMean(phi), harmonicMean(phi), geometricMean(phi), linearMean(phi)}) {
            for (const MatrixXd* v : {&f.Xvalue, &f.Yvalue, &f.Zvalue}) {
                for (Eigen::Index i = 0; i < v->size(); ++i) EXPECT_NEAR(v->data()[i], 2.0, 1e-12);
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
    for (const auto& c : allMeshes()) {
        SCOPED_TRACE(c.name);
        auto BC   = createBC(c.mesh);
        int  seed = 10;
        for (sBC* s : sides(BC)) { // Robin data that varies along each side
            scramble(s->A, 0.5, 1.0, seed++);
            scramble(s->B, 0.5, 1.0, seed++);
            scramble(s->C, -1.0, 1.0, seed++);
        }
        for (sBC* s : {&BC.Left, &BC.Bottom, &BC.Back}) s->A *= -1.0; // outward normal

        auto       bc  = boundaryCondition(BC);
        SpMat      M   = std::get<0>(bc) + linearSourceTerm(c.mesh, 1.0);
        VectorXd   rhs = std::get<1>(bc) + constantSourceTerm(scrambledCells(c.mesh, 1.0, 2.0));
        const auto phi = solvePDE(c.mesh, M, rhs);

        const auto rebuilt = createCellVariable(c.mesh, interiorValues(phi), &BC);
        EXPECT_LT((rebuilt.Value - phi.Value).cwiseAbs().maxCoeff(), 1e-10);
    }
}

TEST(Geometry, PeriodicBoundariesWrapInEveryDirection)
{
    VectorXd f = VectorXd::LinSpaced(6, 0.5, 1.5);
    for (const auto& m : {createMesh1D(f).MS, createMesh2D(f, f).MS, createMesh3D(f, f, f).MS}) {
        for (int axis = 0; axis < rankOf(m); ++axis) {
            SCOPED_TRACE("rank " + std::to_string(rankOf(m)) + " axis " + std::to_string(axis));
            auto BC = createBC(m);
            auto s  = sides(BC);
            s[2 * axis]->Periodic = s[2 * axis + 1]->Periodic = true;

            auto     bc  = boundaryCondition(BC);
            SpMat    M   = std::get<0>(bc) + linearSourceTerm(m, 1.0) - diffusionTerm(createFaceVariable(m, 0.1));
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
    for (const auto& c : allMeshes()) {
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
    for (const auto& c : allMeshes()) {
        SCOPED_TRACE(c.name);
        const auto old = createCellVariable(c.mesh, 1.0);
        const auto phi = solveExplicitPDE(old, 0.5, constantSourceTerm(c.mesh, 4.0), createBC(c.mesh));
        EXPECT_LT((interiorValues(phi).array() - 3.0).abs().maxCoeff(), 1e-12);
    }
}

TEST(Geometry, TwoDimensionalMeshWithOneRow)
{
    auto m  = createMesh2D(8, 1, 1.0, 1.0).MS;
    EXPECT_LT(radialConductionError(m, [](double x) { return 1.0 - x; }), 1e-12);
}

TEST(Geometry, CylindricalMeshLimitsTheAngleNotTheHeight)
{
    auto m = createMeshCylindrical3D(3, 4, 5, 1.0, 7.0, 10.0).MS;
    EXPECT_NEAR(m.Facecenters.Y(4), 2.0 * std::acos(-1.0), 1e-12);
    EXPECT_NEAR(m.Facecenters.Z(5), 10.0, 1e-12);
}
