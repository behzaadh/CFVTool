// oneMKL PARDISO: direct, several threads.
#include "acidizing_core_flood.hpp"

int main(int argc, char **argv)
{
    SolverOptions options;
    options.library = SolverLibrary::MKL;
    options.solver = LinearSolver::Direct;
    return profile(argc, argv, "mkl_direct", options);
}
