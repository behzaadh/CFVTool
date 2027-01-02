// oneMKL FGMRES with incomplete LU: iterative, several threads except for the factorization.
#include "acidizing_core_flood.hpp"

int main(int argc, char **argv)
{
    SolverOptions options;
    options.library = SolverLibrary::MKL;
    options.solver = LinearSolver::Iterative;
    options.preconditioner = Preconditioner::ILUT;
    options.dropTolerance = 1e-4; // faster here than the default values
    options.fillFactor = 10;
    options.tolerance = 1e-12; // with 1e-10, errors in the pressure change the result of the simulation
    return profile(argc, argv, "mkl_iterative_ilut", options);
}
