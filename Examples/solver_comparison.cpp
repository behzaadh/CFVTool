// Compares the direct and the iterative solver on one implicit step of convection and diffusion
// with strongly varying diffusivity. Helps to choose SolverOptions and the number of threads.
//
// Usage: solver_comparison [dimensions] [cells per side] [time step] [direct] [threads]
// A time step of 0 solves the steady problem. "direct" set to 0 leaves out the direct solver,
// which takes very long on large 3D meshes.
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#include "cfvtool.h"

int main(int argc, char **argv)
{
    using namespace CFVTool;
    const int dimensions = argc > 1 ? std::atoi(argv[1]) : 3;
    const int n = argc > 2 ? std::atoi(argv[2]) : 15;
    const double dt = argc > 3 ? std::atof(argv[3]) : 0.0;
    const bool direct = argc > 4 ? std::atoi(argv[4]) != 0 : true;
    if (argc > 5)
    {
        setSolverThreads(std::atoi(argv[5]));
    }

    const MeshStructure mesh = dimensions == 2 ? createMesh2D(n, n, 1.0, 1.0).MS : createMesh3D(n, n, n, 1.0, 1.0, 1.0).MS;
    auto BC = createBC(mesh);
    BC.Left.A.setZero();
    BC.Left.B.setOnes();
    BC.Left.C.setOnes();
    BC.Right.A.setZero();
    BC.Right.B.setOnes();

    // Diffusivity between 0.03 and 30.
    auto D = createCellVariable(mesh, 1.0);
    for (Eigen::Index i = 0; i < D.Value.size(); ++i)
    {
        D.Value.data()[i] = std::pow(10.0, 1.5 * std::sin(0.37 * i) * std::cos(0.011 * i));
    }

    const auto [Mbc, rhsBC] = boundaryCondition(BC);
    SpMat M = convectionUpwindTerm(createFaceVariable(mesh, 5.0)) - diffusionTerm(harmonicMean(D)) + Mbc;
    VectorXd rhs = rhsBC;
    if (dt > 0.0)
    {
        const auto [Mt, rhsT] = transientTerm(createCellVariable(mesh, 0.3), dt, 1.0);
        M += Mt;
        rhs += rhsT;
    }
    std::cout << dimensions << "D, " << M.rows() << " unknowns\n";

    VectorXd reference;
    const auto run = [&](const std::string &name, const SolverOptions &options)
    {
        const auto start = std::chrono::steady_clock::now();
        const VectorXd x = solveLinearSystem(M, rhs, options);
        const std::chrono::duration<double, std::milli> time = std::chrono::steady_clock::now() - start;
        if (reference.size() == 0)
        {
            reference = x;
        }
        const double difference = (x - reference).cwiseAbs().maxCoeff();
        std::cout << std::left << std::setw(28) << name << std::right << std::fixed << std::setprecision(1)
                  << std::setw(10) << time.count() << " ms   largest difference " << std::scientific << difference << "\n";
        if (!(difference < 1e-5))
        {
            throw std::runtime_error("the solvers do not agree");
        }
    };

    for (auto library : {SolverLibrary::Eigen, SolverLibrary::MKL})
    {
        if (library == SolverLibrary::MKL && !hasMKL())
        {
            break;
        }
        const std::string name = library == SolverLibrary::MKL ? "MKL " : "Eigen ";
        SolverOptions options;
        options.library = library;
        if (direct)
        {
            run(name + "direct", options);
        }
        options.solver = LinearSolver::Iterative;
        run(name + "iterative, ILUT", options);
        options.preconditioner = Preconditioner::Diagonal;
        run(name + "iterative, diagonal", options);
    }
    return 0;
}
