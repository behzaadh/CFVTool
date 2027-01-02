// Eigen BiCGSTAB with incomplete LU: iterative, the products with the matrix use several threads.
#include "acidizing_core_flood.hpp"

int main(int argc, char **argv)
{
    SolverOptions options;
    options.library = SolverLibrary::Eigen;
    options.solver = LinearSolver::Iterative;
    options.preconditioner = Preconditioner::ILUT;
    options.dropTolerance = 1e-4; // faster here than the default values
    options.fillFactor = 10;
    return profile(argc, argv, "eigen_iterative_ilut", options);
}
