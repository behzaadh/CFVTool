// Block systems, scaling of badly conditioned equations, and Rhie-Chow interpolation.
#include <gtest/gtest.h>

#include "cfvtool.h"
#include "test_helpers.hpp"

#include <cmath>
#include <stdexcept>

using namespace CFVTool;

TEST(BlockSystem, BlocksLandInTheRightPlace)
{
    const auto dense = [](int rows, int cols, double start)
    {
        MatrixXd m(rows, cols);
        for (Eigen::Index i = 0; i < m.size(); ++i)
            m.data()[i] = start + i;
        return m;
    };
    const MatrixXd A = dense(2, 3, 1.0), B = dense(2, 2, 20.0), C = dense(1, 2, 40.0);
    const MatrixXd M = blockMatrix({{SpMat(A.sparseView()), SpMat(B.sparseView())}, {SpMat(), SpMat(C.sparseView())}});

    MatrixXd expected = MatrixXd::Zero(3, 5);
    expected.topLeftCorner(2, 3) = A;
    expected.topRightCorner(2, 2) = B;
    expected.bottomRightCorner(1, 2) = C;
    EXPECT_EQ(M, expected);

    const SpMat a = A.sparseView(), c = C.sparseView();
    EXPECT_THROW(blockMatrix({{a, c}}), std::invalid_argument);       // different heights
    EXPECT_THROW(blockMatrix({{a}, {c}}), std::invalid_argument);     // different widths
    EXPECT_THROW(blockMatrix({{a, a}, {a}}), std::invalid_argument);  // missing block
    EXPECT_THROW(blockMatrix({{a, SpMat()}}), std::invalid_argument); // width unknown
}

// D a'' = k (a - b), D b'' = k (b - a). The sum is linear and the difference is a sinh.
TEST(BlockSystem, CoupledReactionDiffusionMatchesTheExactSolution)
{
    const double D = 0.3, k = 2.0, s = std::sqrt(2.0 * k / D);
    for (int N : {100, 400})
    { // below and above the size limit of the dense fallback
        const auto m = createMesh1D(N, 1.0).MS;
        auto BCa = createBC(m), BCb = createBC(m);
        setDirichlet(BCa.Left, 1.0);
        setDirichlet(BCa.Right, 0.0);
        setDirichlet(BCb.Left, 0.0);
        setDirichlet(BCb.Right, 0.0);
        const auto a = boundaryCondition(BCa), b = boundaryCondition(BCb);
        const SpMat own = linearSourceTerm(m, k) - diffusionTerm(createFaceVariable(m, D));
        const SpMat couple = linearSourceTerm(m, -k);

        // The second equation is given in far smaller units, as happens with permeability.
        const double unit = 1e-18;
        const SpMat M = blockMatrix({{own + std::get<0>(a), couple},
                                     {unit * couple, unit * (own + std::get<0>(b))}});
        const VectorXd rhs = blockVector({std::get<1>(a), unit * std::get<1>(b)});
        const auto x = solveBlockPDE(m, M, rhs);
        ASSERT_EQ(x.size(), 2u);

        double error = 0.0;
        for (int i = 0; i < N; ++i)
        {
            const double xc = m.Cellcenters.X(i), sum = 1.0 - xc, diff = std::sinh(s * (1.0 - xc)) / std::sinh(s);
            error = std::max({error, std::fabs(x[0].Value(i + 1, 0) - 0.5 * (sum + diff)),
                              std::fabs(x[1].Value(i + 1, 0) - 0.5 * (sum - diff))});
        }
        EXPECT_LT(error, 1.0 / (N * N)); // second order
    }
}

TEST(Solver, TinyCoefficientsDoNotChangeTheSolution)
{
    for (int N : {20, 600})
    {
        const auto m = createMesh1D(N, 1.0 * N).MS;
        auto BC = createBC(m);
        setDirichlet(BC.Left, 1.0);
        setDirichlet(BC.Right, 0.0);
        const auto bc = boundaryCondition(BC);
        for (double D : {1.0, 1e-13, 1e-16, 1e-20})
        {
            SCOPED_TRACE("N " + std::to_string(N) + " D " + std::to_string(std::log10(D)));
            const SpMat M = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, D));
            const MatrixXd T = interiorValues(solvePDE(m, M, std::get<1>(bc)));
            for (int i = 0; i < N; ++i)
                ASSERT_NEAR(T(i, 0), 1.0 - (i + 0.5) / N, 1e-10);
        }
    }
}

// A closed domain without a time term fixes the solution only up to a constant.
TEST(Solver, SmallSingularSystemsGiveALeastSquaresSolution)
{
    for (int nx : {5, 20, 40})
    {
        SCOPED_TRACE(nx);
        const auto m = createMesh2D(nx, 5, 1.0, 1.0).MS;
        const SpMat M = std::get<0>(boundaryCondition(createBC(m))) - diffusionTerm(createFaceVariable(m, 1.0));

        const VectorXd reachable = M * flat(scrambledCells(m, 0.0, 1.0));
        EXPECT_LT(maxError(M * solveLinearSystem(M, reachable), reachable), 1e-8);

        // A net source has nowhere to go: no exact solution exists, but the result stays bounded.
        EXPECT_LT(solveLinearSystem(M, constantSourceTerm(m, 1.0)).cwiseAbs().maxCoeff(), 1e3);
    }
}

TEST(Solver, FailuresAreReported)
{
    const auto m = createMesh1D(600, 1.0).MS;
    const SpMat zero(602, 602);
    const VectorXd ones = VectorXd::Ones(602);
    EXPECT_THROW(solvePDE(m, zero, ones), std::runtime_error);
    EXPECT_THROW(solvePDE(m, diffusionTerm(createFaceVariable(m, std::nan(""))), ones), std::runtime_error);
    // Closed domain without a time term: constants are in the null space.
    const SpMat closed = std::get<0>(boundaryCondition(createBC(m))) - diffusionTerm(createFaceVariable(m, 1.0));
    EXPECT_THROW(solvePDE(m, closed, ones), std::runtime_error);
    EXPECT_THROW(solvePDE(createMesh1D(5, 1.0).MS, zero, ones), std::invalid_argument); // wrong mesh
    EXPECT_THROW(splitCells(m, VectorXd::Ones(603)), std::invalid_argument);
}

/** All iterative solvers of this build. */
static std::vector<std::pair<std::string, SolverOptions>> iterativeSolvers()
{
    std::vector<std::pair<std::string, SolverOptions>> result;
    for (auto library : {SolverLibrary::Eigen, SolverLibrary::MKL})
    {
        for (auto preconditioner : {Preconditioner::ILUT, Preconditioner::Diagonal})
        {
            SolverOptions options;
            options.solver = LinearSolver::Iterative;
            options.library = library;
            options.preconditioner = preconditioner;
            if (library == SolverLibrary::Eigen || hasMKL())
            {
                result.emplace_back(std::string(library == SolverLibrary::MKL ? "MKL" : "Eigen") + (preconditioner == Preconditioner::ILUT ? " ILUT" : " diagonal"), options);
            }
        }
    }
    return result;
}

TEST(IterativeSolver, AgreesWithTheDirectSolverOnEveryGeometry)
{
    for (const auto &c : allMeshes())
    {
        auto BC = createBC(c.mesh);
        setDirichlet(BC.Left, 1.0);
        const auto bc = boundaryCondition(BC);
        const SpMat M = convectionUpwindTerm(scrambledFaces(c.mesh, -0.2, 0.2)) -
                        diffusionTerm(scrambledFaces(c.mesh, 0.5, 2.0)) + std::get<0>(bc);
        const VectorXd b = std::get<1>(bc) + constantSourceTerm(c.mesh, 1.0);
        const auto direct = solvePDE(c.mesh, M, b);
        for (const auto &[name, options] : iterativeSolvers())
        {
            SCOPED_TRACE(c.name + ", " + name);
            EXPECT_LT(maxError(flat(solvePDE(c.mesh, M, b, options)), flat(direct)), 1e-7);
        }
    }
}

// More than 20000 matrix entries, so that Eigen uses several threads if OpenMP is enabled.
TEST(IterativeSolver, AgreesWithTheDirectSolverOnALargeBlockSystem)
{
    const auto m = createMesh2D(60, 50, 1.0, 1.0).MS;
    auto BC = createBC(m);
    setDirichlet(BC.Left, 1.0);
    const auto bc = boundaryCondition(BC);
    // The coefficients differ by 15 orders of magnitude, as with pressure and saturation.
    const SpMat M1 = 1e-15 * SpMat(std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0)));
    const SpMat M2 = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0)) + linearSourceTerm(m, 1.0);
    const SpMat M = blockMatrix({{M1, SpMat()}, {linearSourceTerm(m, -1.0), M2}});
    const VectorXd b = blockVector({1e-15 * std::get<1>(bc), std::get<1>(bc)});
    EXPECT_GT(M.nonZeros(), 20000);

    const auto direct = solveBlockPDE(m, M, b);
    for (const auto &[name, options] : iterativeSolvers())
    {
        SCOPED_TRACE(name);
        const auto x = solveBlockPDE(m, M, b, options);
        EXPECT_LT(maxError(flat(x[0]), flat(direct[0])), 1e-6);
        EXPECT_LT(maxError(flat(x[1]), flat(direct[1])), 1e-6);
    }
}

TEST(IterativeSolver, FailuresAreReported)
{
    const auto m = createMesh2D(20, 20, 1.0, 1.0).MS;
    auto BC = createBC(m);
    setDirichlet(BC.Left, 1.0);
    const auto bc = boundaryCondition(BC);
    const SpMat M = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0));

    for (auto [name, options] : iterativeSolvers())
    {
        SCOPED_TRACE(name);
        EXPECT_EQ(solveLinearSystem(M, VectorXd::Zero(M.rows()), options).cwiseAbs().maxCoeff(), 0.0);

        // Closed domain with a net source: there is no steady solution.
        const SpMat closed = std::get<0>(boundaryCondition(createBC(m))) - diffusionTerm(createFaceVariable(m, 1.0));
        EXPECT_THROW(solveLinearSystem(closed, constantSourceTerm(m, 1.0), options), std::runtime_error);

        options.maxIterations = 1;
        EXPECT_THROW(solveLinearSystem(M, std::get<1>(bc), options), std::runtime_error);
    }
}

TEST(SolverLibrary, EveryLibraryAndThreadCountGivesTheSameResult)
{
    const auto m = createMesh2D(60, 50, 1.0, 1.0).MS;
    auto BC = createBC(m);
    setDirichlet(BC.Left, 1.0);
    const auto bc = boundaryCondition(BC);
    const SpMat M = std::get<0>(bc) - diffusionTerm(scrambledFaces(m, 0.5, 2.0));
    const VectorXd b = std::get<1>(bc) + constantSourceTerm(m, 1.0);

    SolverOptions options;
    options.library = SolverLibrary::Eigen;
    const VectorXd reference = solveLinearSystem(M, b, options);
    options.library = SolverLibrary::MKL;
    if (!hasMKL())
    {
        EXPECT_THROW(solveLinearSystem(M, b, options), std::invalid_argument);
    }
    for (int threads : {1, 2, 4})
    {
        SCOPED_TRACE(threads);
        setSolverThreads(threads);
        if (hasMKL())
        {
            EXPECT_LT(maxError(solveLinearSystem(M, b, options), reference), 1e-10);
        }
        for (auto [name, iterative] : iterativeSolvers())
        {
            SCOPED_TRACE(name);
            iterative.tolerance = 1e-12; // this matrix turns a residual of 1e-10 into an error of 1e-7
            EXPECT_LT(maxError(solveLinearSystem(M, b, iterative), reference), 1e-7);
        }
    }
    EXPECT_THROW(setSolverThreads(0), std::invalid_argument);
}

// ---------------------------------------------------------------------------
// Solver that is kept between time steps

/** Solves with the kept solver and with a new one of Eigen. */
static void expectSameSolution(PDESolver &solver, const SpMat &M, const VectorXd &b)
{
    SolverOptions options;
    options.library = SolverLibrary::Eigen;
    EXPECT_LT(maxError(solver.solveLinearSystem(M, b), solveLinearSystem(M, b, options)), 1e-9);
}

TEST(KeptSolver, AnalysesAgainOnlyIfTheStructureOrTheThreadsChange)
{
    const auto m = createMesh2D(40, 30, 1.0, 1.0).MS;
    auto BC = createBC(m);
    setDirichlet(BC.Left, 1.0);
    const auto bc = boundaryCondition(BC);
    const SpMat Mbc = std::get<0>(bc);
    const VectorXd b = std::get<1>(bc) + constantSourceTerm(m, 1.0);
    const auto analyses = [](int count)
    { return hasMKL() ? count : 0; };

    setSolverThreads(1);
    PDESolver solver;
    EXPECT_EQ(solver.analysisCount(), 0);
    for (double largest : {2.0, 50.0, 1e4})
    {
        expectSameSolution(solver, Mbc - diffusionTerm(scrambledFaces(m, 0.5, largest)), b);
    }
    EXPECT_EQ(solver.analysisCount(), analyses(1));

    // Without diffusion in y, the matrix has fewer entries.
    FaceVariable D = scrambledFaces(m, 0.5, 2.0);
    D.Yvalue.setZero();
    const SpMat onlyX = Mbc - diffusionTerm(D);
    expectSameSolution(solver, onlyX, b);
    expectSameSolution(solver, 3.0 * onlyX, b);
    EXPECT_EQ(solver.analysisCount(), analyses(2));

    setSolverThreads(2);
    expectSameSolution(solver, onlyX, b);
    EXPECT_EQ(solver.analysisCount(), analyses(3));
}

TEST(KeptSolver, FactorizesOnlyIfTheMatrixChanges)
{
    for (const int n : {10, 40}) // with fewer than 500 unknowns and with more
    {
        const auto m = createMesh2D(n, 30, 1.0, 1.0).MS;
        auto BC = createBC(m);
        setDirichlet(BC.Left, 1.0);
        const auto bc = boundaryCondition(BC);
        const SpMat M = std::get<0>(bc) - diffusionTerm(scrambledFaces(m, 0.5, 2.0));
        const VectorXd b = std::get<1>(bc) + constantSourceTerm(m, 1.0);
        for (auto library : {SolverLibrary::Eigen, SolverLibrary::Automatic})
        {
            SCOPED_TRACE(n);
            SolverOptions options;
            options.library = library;
            PDESolver solver(options);
            for (double factor : {1.0, -2.0, 0.0, 5.0})
            {
                expectSameSolution(solver, M, factor * b);
            }
            EXPECT_EQ(solver.factorizationCount(), 1);

            SpMat changed = M; // one value, in the last digits
            changed.coeffRef(n + 5, n + 5) *= 1.0 + 1e-12;
            expectSameSolution(solver, changed, b);
            EXPECT_EQ(solver.factorizationCount(), 2);
            expectSameSolution(solver, M, b);
            EXPECT_EQ(solver.factorizationCount(), 3);
        }
    }
}

TEST(Solver, LargeSystemsWithoutASolutionAreReported)
{
    const auto m = createMesh2D(30, 25, 1.0, 1.0).MS;
    const SpMat closed = std::get<0>(boundaryCondition(createBC(m))) - diffusionTerm(createFaceVariable(m, 1.0));
    for (auto library : {SolverLibrary::Eigen, SolverLibrary::Automatic})
    {
        SolverOptions options;
        options.library = library;
        EXPECT_THROW(solvePDE(m, closed, constantSourceTerm(m, 1.0), options), std::runtime_error);
    }
}

TEST(KeptSolver, AnalysesAgainIfTheOldPivotsAreNotAccurate)
{
    // Pairs of equations. The large entries move from the diagonal to the other places.
    const int n = 600;
    const auto pairs = [&](double diagonal, double other)
    {
        std::vector<Eigen::Triplet<double>> entries;
        for (int i = 0; i < n; ++i)
        {
            entries.emplace_back(i, i, diagonal);
            entries.emplace_back(i, i % 2 == 0 ? i + 1 : i - 1, other);
            entries.emplace_back(i, (i + 7) % n, 0.1);
        }
        SpMat M(n, n);
        M.setFromTriplets(entries.begin(), entries.end());
        return M;
    };
    const VectorXd b = VectorXd::LinSpaced(n, 1.0, 2.0);
    PDESolver solver;
    for (double small : {1e-3, 1e-9, 1e-15})
    {
        SCOPED_TRACE(small);
        expectSameSolution(solver, pairs(1.0, small), b);
        expectSameSolution(solver, pairs(small, 1.0), b);
    }
    if (hasMKL())
    {
        EXPECT_GT(solver.analysisCount(), 1); // the structure is always the same
    }
}

TEST(KeptSolver, WorksAfterAFailureAndForEveryMethod)
{
    const auto m = createMesh2D(30, 25, 1.0, 1.0).MS;
    auto BC = createBC(m);
    const SpMat closed = std::get<0>(boundaryCondition(BC)) - diffusionTerm(createFaceVariable(m, 1.0));
    setDirichlet(BC.Left, 1.0);
    const auto bc = boundaryCondition(BC);
    const SpMat M = std::get<0>(bc) - diffusionTerm(createFaceVariable(m, 1.0));
    const VectorXd b = std::get<1>(bc) + constantSourceTerm(m, 1.0);

    auto solvers = iterativeSolvers();
    solvers.emplace_back("direct", SolverOptions{});
    for (const auto &[name, options] : solvers)
    {
        SCOPED_TRACE(name);
        PDESolver solver(options);
        const VectorXd x = flat(solvePDE(m, M, b, options));
        EXPECT_LT(maxError(flat(solver.solvePDE(m, M, b)), x), 1e-9);
        EXPECT_THROW(solver.solvePDE(m, closed, constantSourceTerm(m, 1.0)), std::runtime_error);
        EXPECT_THROW(solver.solvePDE(m, std::nan("") * M, b), std::runtime_error);
        EXPECT_LT(maxError(flat(solver.solvePDE(m, M, b)), x), 1e-9);

        PDESolver moved = std::move(solver);
        const auto both = moved.solveBlockPDE(m, blockMatrix({{M, SpMat()}, {SpMat(), M}}), blockVector({b, 2.0 * b}));
        ASSERT_EQ(both.size(), 2u);
        EXPECT_LT(maxError(flat(both[1]), 2.0 * x), 1e-6);
    }
    if (!hasMKL())
    {
        SolverOptions options;
        options.library = SolverLibrary::MKL;
        EXPECT_THROW(PDESolver{options}, std::invalid_argument);
    }
}

// ---------------------------------------------------------------------------
// Rhie-Chow interpolation
// ---------------------------------------------------------------------------
namespace
{

    /** Cell gradient of P as two cell fields with zero-gradient ghosts. */
    std::pair<CellVariable, CellVariable> cellGradient(const CellVariable &P)
    {
        const auto g = gradientCellTerm(P);
        return {createCellVariable(P.Domain, g.Xvalue), createCellVariable(P.Domain, g.Yvalue)};
    }

} // namespace

TEST(RhieChow, LinearPressureLeavesTheAveragedVelocity)
{
    const auto m = createMesh2D(6, 5, 3.0, 1.0).MS;
    const auto U = scrambledCells(m, -1.0, 1.0), V = 2.0 * U, aP = scrambledCells(m, 1.0, 2.0);
    auto P = createCellVariable(m, 0.0);
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 7; ++j)
            P.Value(i, j) = 3.0 * i - 2.0 * j;

    const auto grad = cellGradient(P);
    const auto face = RhieChow(U, V, aP, aP, P, grad.first, grad.second);
    const auto u = arithmeticMean(U), v = arithmeticMean(V);
    EXPECT_LT((face.Xvalue - u.Xvalue).middleRows(1, 5).cwiseAbs().maxCoeff(), 1e-12);
    EXPECT_LT((face.Yvalue - v.Yvalue).middleCols(1, 4).cwiseAbs().maxCoeff(), 1e-12);
    // Closed cavity: nothing crosses the walls.
    EXPECT_EQ(face.Xvalue.row(0).cwiseAbs().sum() + face.Xvalue.row(6).cwiseAbs().sum(), 0.0);
    EXPECT_EQ(face.Yvalue.col(0).cwiseAbs().sum() + face.Yvalue.col(5).cwiseAbs().sum(), 0.0);
}

// A checkerboard pressure has no cell-centred gradient, but the face velocities must see it.
TEST(RhieChow, CheckerboardPressureIsDetected)
{
    const auto m = createMesh2D(6, 6, 3.0, 1.5).MS;
    const double dx = 0.5, dy = 0.25, aP = 4.0;
    const auto zero = createCellVariable(m, 0.0), a = createCellVariable(m, aP);
    auto P = zero;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            P.Value(i, j) = (i + j) % 2 ? 1.0 : -1.0;

    const auto grad = cellGradient(P);
    EXPECT_LT(interiorValues(grad.first).cwiseAbs().maxCoeff(), 1e-12);
    const auto face = RhieChow(zero, zero, a, a, P, grad.first, grad.second);
    // Face (i, j) lies between padded cells i and i + 1 of row j + 1.
    for (int i = 1; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
        { // next to the walls as well
            const double jump = P.Value(i + 1, j + 1) - P.Value(i, j + 1);
            EXPECT_NEAR(face.Xvalue(i, j), -dx * dy / aP * jump / dx, 1e-12);
            const double jumpY = P.Value(j + 1, i + 1) - P.Value(j + 1, i);
            EXPECT_NEAR(face.Yvalue(j, i), -dx * dy / aP * jumpY / dy, 1e-12);
        }
    EXPECT_THROW(RhieChow(zero, zero, a, a, createCellVariable(createMeshRadial2D(6, 6, 1.0, 1.0).MS, 0.0),
                          zero, zero),
                 std::invalid_argument);
}
