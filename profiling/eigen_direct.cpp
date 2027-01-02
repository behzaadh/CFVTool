// Eigen SparseLU: direct, always one thread.
#include "acidizing_core_flood.hpp"

int main(int argc, char **argv)
{
    SolverOptions options;
    options.library = SolverLibrary::Eigen;
    options.solver = LinearSolver::Direct;
    return profile(argc, argv, "eigen_direct", options);
}
