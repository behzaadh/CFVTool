// Field arithmetic, integrals, cell gradients and variable-coefficient time terms.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "internal/GridGeometry.hpp"
#include "test_helpers.hpp"

#include <cmath>
#include <functional>
#include <stdexcept>

using namespace CFVTool;

namespace
{

    /** Compare a binary field operation with the same operation on every element. */
    template <typename Field>
    void expectElementwise(const Field &a, const Field &b)
    {
        using Fn = std::function<double(double, double)>;
        const auto check = [&](const Field &result, const Fn &f, const char *name)
        {
            SCOPED_TRACE(name);
            const auto pa = internal::components(a), pb = internal::components(b), pr = internal::components(result);
            for (std::size_t c = 0; c < pa.size(); ++c)
            {
                ASSERT_EQ(pr[c]->rows(), pa[c]->rows());
                ASSERT_EQ(pr[c]->cols(), pa[c]->cols());
                for (Eigen::Index i = 0; i < pa[c]->size(); ++i)
                {
                    ASSERT_DOUBLE_EQ(pr[c]->data()[i], f(pa[c]->data()[i], pb[c]->data()[i]));
                }
            }
        };
        check(a + b, [](double x, double y)
              { return x + y; }, "+");
        check(a - b, [](double x, double y)
              { return x - y; }, "-");
        check(a * b, [](double x, double y)
              { return x * y; }, "*");
        check(a / b, [](double x, double y)
              { return x / y; }, "/");
        check(pow(a, b), [](double x, double y)
              { return std::pow(x, y); }, "pow");
        check(a > b, [](double x, double y)
              { return x > y; }, ">");
        check(a >= b, [](double x, double y)
              { return x >= y; }, ">=");
        check(a < b, [](double x, double y)
              { return x < y; }, "<");
        check(a <= b, [](double x, double y)
              { return x <= y; }, "<=");
        check(a == b, [](double x, double y)
              { return x == y; }, "==");
        check(a != b, [](double x, double y)
              { return x != y; }, "!=");
        check((a > 1.0) & (b > 1.0), [](double x, double y)
              { return x > 1.0 && y > 1.0; }, "&");
        check((a > 1.0) | (b > 1.0), [](double x, double y)
              { return x > 1.0 || y > 1.0; }, "|");
        check(!(a > 1.0), [](double x, double)
              { return !(x > 1.0); }, "!");

        // A number on either side; the order matters.
        check(a - 2, [](double x, double)
              { return x - 2.0; }, "field - number");
        check(2 - a, [](double x, double)
              { return 2.0 - x; }, "number - field");
        check(3.0 / a, [](double x, double)
              { return 3.0 / x; }, "number / field");
        check(pow(2.0, a), [](double x, double)
              { return std::pow(2.0, x); }, "pow(number, field)");
        check(1.0 < a, [](double x, double)
              { return 1.0 < x; }, "number < field");

        check(-a, [](double x, double)
              { return -x; }, "unary -");
        check(abs(a - 1.0), [](double x, double)
              { return std::fabs(x - 1.0); }, "abs");
        check(sqrt(a), [](double x, double)
              { return std::sqrt(x); }, "sqrt");
        check(exp(a), [](double x, double)
              { return std::exp(x); }, "exp");
        check(log(a), [](double x, double)
              { return std::log(x); }, "log");
        check(atan(a), [](double x, double)
              { return std::atan(x); }, "atan");

        Field c = a;
        c += b;
        c *= 2.0;
        c -= b;
        c /= b;
        check(c, [](double x, double y)
              { return ((x + y) * 2.0 - y) / y; }, "in-place");
        c = a;
        c *= c;
        check(c, [](double x, double)
              { return x * x; }, "in-place with itself");
    }

} // namespace

TEST(FieldOperations, OperatorsWorkElementwiseOnEveryMesh)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        auto a = scrambledCells(c.mesh, 0.5, 2.0), b = a;
        scramble(b.Value, 0.5, 2.0, 21);
        b.Value(1, 0) = a.Value(1, 0); // so that == and >= see an equal pair
        expectElementwise(a, b);

        auto f = scrambledFaces(c.mesh, 0.5, 2.0), g = f;
        scramble(g.Xvalue, 0.5, 2.0, 22);
        g.Xvalue(1, 0) = f.Xvalue(1, 0);
        expectElementwise(f, g);

        const auto v = gradientCellTerm(a) * 0.0 + 1.5;
        expectElementwise(v, v / 2.0);
    }
}

TEST(FieldOperations, FunctionsMixFieldsAndNumbers)
{
    const auto f = [](double x, double y, double z)
    { return x + 10.0 * y * z; };
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto a = scrambledCells(c.mesh, 0.5, 2.0);
        EXPECT_LT((celleval(f, a, 3.0, a).Value - (a + 30.0 * a).Value).cwiseAbs().maxCoeff(), 1e-12);

        const auto u = scrambledFaces(c.mesh, 0.5, 2.0);
        const auto r = funceval(f, u, u, 2) - (u + 20.0 * u);
        EXPECT_LT(r.Xvalue.cwiseAbs().maxCoeff(), 1e-12);
        EXPECT_EQ(r.Yvalue.size(), u.Yvalue.size());
        EXPECT_EQ(r.Zvalue.size(), u.Zvalue.size());
    }
}

TEST(FieldOperations, FieldsOfDifferentSizeAreRejected)
{
    const auto a = createCellVariable(createMesh1D(5, 1.0).MS, 1.0);
    const auto b = createCellVariable(createMesh1D(6, 1.0).MS, 1.0);
    EXPECT_THROW(a + b, std::invalid_argument);
}

// ---------------------------------------------------------------------------
// Volumes and integrals
// ---------------------------------------------------------------------------
TEST(DomainIntegral, VolumesMatchTheExactShapes)
{
    // The meshes span r = 0.5..1.6, y = 0.4..1.35, z = 0..1.
    const double pi = std::acos(-1.0), dr2 = 1.6 * 1.6 - 0.25, dr3 = std::pow(1.6, 3) - 0.125;
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const double volume = domainInt(createCellVariable(c.mesh, 1.0));
        double exact = 0.0, tolerance = 1e-12;
        if (c.name == "Cartesian1D")
            exact = 1.1;
        if (c.name == "Cylindrical1D")
            exact = pi * dr2;
        if (c.name == "Spherical1D")
            exact = 4.0 / 3.0 * pi * dr3;
        if (c.name == "Cartesian2D" || c.name == "Cartesian3D")
            exact = 1.1 * 0.95;
        if (c.name == "Cylindrical2D")
            exact = pi * dr2 * 0.95;
        if (c.name == "Radial2D" || c.name == "Cylindrical3D")
            exact = 0.5 * dr2 * 0.95;
        if (c.name == "Spherical3D")
        {
            exact = dr3 / 3.0 * (std::cos(0.4) - std::cos(1.35));
            tolerance = 5e-3; // midpoint volume
        }
        EXPECT_NEAR(volume, exact, tolerance * exact);
        EXPECT_NEAR(interiorValues(cellVolume(c.mesh)).sum(), volume, 1e-12);
    }
}

// Whatever leaves one cell enters the next, so only the domain boundary can change the total.
TEST(DomainIntegral, DivergenceOfAFluxWithClosedBoundariesIntegratesToZero)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const internal::GridGeometry g(c.mesh);
        auto F = scrambledFaces(c.mesh, -1.0, 1.0);
        internal::withGeometry(c.mesh, [&](const auto &g)
                               { g.forEachAxis([&](auto axis)
                                               {
            double *f = internal::faceComponent(F, axis).data();
            g.forEachFace(axis, [&](Eigen::Index face, Eigen::Index, Eigen::Index, int q, int, int) {
                if (q == 0 || q == g.n[axis]) f[face] = 0.0;
            }); }); });
        const VectorXd div = divergenceTerm(F);
        EXPECT_GT(div.cwiseAbs().maxCoeff(), 0.1);
        EXPECT_NEAR(domainInt(CellVariable(c.mesh, MatrixXd::Map(div.data(), g.paddedRows(), g.paddedCols()))),
                    0.0, 1e-12);
    }
}

// ---------------------------------------------------------------------------
// Cell-centred gradient
// ---------------------------------------------------------------------------
TEST(GradientCellTerm, IsExactForALinearFieldOnNonUniformMeshes)
{
    for (const auto &c : allMeshes())
    {
        internal::withGeometry(c.mesh, [&](const auto &g)
                               { g.forEachAxis([&](auto axis)
                                               {
            SCOPED_TRACE(c.name + " axis " + std::to_string(axis));
            // phi = coordinate along the axis, ghosts included.
            const VectorXd &w = g.width(axis);
            VectorXd x(w.size());
            x(0) = 0.0;
            for (Eigen::Index q = 1; q < w.size(); ++q)
                x(q) = x(q - 1) + 0.5 * (w(q - 1) + w(q));

            auto phi = createCellVariable(c.mesh, 0.0);
            for (Eigen::Index p = 0; p < phi.Value.size(); ++p)
            {
                phi.Value.data()[p] = x((p / g.stride[axis]) % w.size());
            }
            const auto grad = gradientCellTerm(phi);
            const MatrixXd *parts[3] = {&grad.Xvalue, &grad.Yvalue, &grad.Zvalue};
            g.forEachCell([&](int i, int j, int k)
                          {
                for (int other = 0; other < g.rank; ++other) {
                    const double expected = other == axis ? 1.0 / g.scale(axis, i, j) : 0.0;
                    EXPECT_NEAR(parts[other]->data()[g.interior(i, j, k)], expected, 1e-12);
                } }); }); });
    }
}

// ---------------------------------------------------------------------------
// Coefficients that vary from cell to cell
// ---------------------------------------------------------------------------
TEST(VariableCoefficient, ImplicitDiffusionConservesTheStoredAmount)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto porosity = scrambledCells(c.mesh, 0.1, 0.9);
        const auto D = scrambledFaces(c.mesh, 0.1, 3.0);
        const auto bc = boundaryCondition(createBC(c.mesh)); // closed
        auto phi = createCellVariable(c.mesh, interiorValues(porosity * porosity));
        const auto start = phi;
        const double stored = domainInt(porosity * phi);

        for (int step = 0; step < 3; ++step)
        {
            const auto t = transientTerm(phi, 0.01, porosity);
            const SpMat M = std::get<0>(t) - diffusionTerm(D) + std::get<0>(bc);
            const VectorXd rhs = std::get<1>(t) + std::get<1>(bc);
            phi = solvePDE(c.mesh, M, rhs);
        }
        EXPECT_NEAR(domainInt(porosity * phi), stored, 1e-12 * stored);
        EXPECT_GT((phi.Value - start.Value).cwiseAbs().maxCoeff(), 1e-2);
    }
}

TEST(VariableCoefficient, UniformFieldGivesTheSameTermAsANumber)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto phi = scrambledCells(c.mesh, 0.5, 2.0);
        const auto number = transientTerm(phi, 0.3, 1.7);
        const auto field = transientTerm(phi, 0.3, createCellVariable(c.mesh, 1.7));
        EXPECT_LT((MatrixXd(std::get<0>(number)) - MatrixXd(std::get<0>(field))).cwiseAbs().maxCoeff(), 1e-12);
        EXPECT_LT(maxError(std::get<1>(number), std::get<1>(field)), 1e-12);
    }
}

TEST(VariableCoefficient, ExplicitStepDividesByTheCoefficient)
{
    for (const auto &c : allMeshes())
    {
        SCOPED_TRACE(c.name);
        const auto porosity = scrambledCells(c.mesh, 0.1, 0.9);
        const auto old = scrambledCells(c.mesh, 1.0, 2.0);
        const auto next = solveExplicitPDE(old, 0.5, flat(porosity), createBC(c.mesh), porosity);
        EXPECT_LT((interiorValues(next) - interiorValues(old + 0.5)).cwiseAbs().maxCoeff(), 1e-12);
    }
}
