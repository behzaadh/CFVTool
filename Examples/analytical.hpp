// Exact solutions and error checks shared by the examples.
#ifndef CFVTOOL_EXAMPLES_ANALYTICAL_H
#define CFVTOOL_EXAMPLES_ANALYTICAL_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

#include "cfvtool.h"

constexpr double pi = 3.14159265358979323846;

// Diffusion into a half space: starts at 0, fixed value 1 at x = 0.
inline double halfSpace(double x, double D, double t)
{
    return std::erfc(x / (2.0 * std::sqrt(D * t)));
}

// Diffusion out of a slab of thickness L: starts at 1, fixed value 0 on both sides.
inline double slab(double x, double L, double D, double t)
{
    double sum = 0.0;
    for (int n = 1; n < 200; n += 2)
    {
        sum += 4.0 / (n * pi) * std::sin(n * pi * x / L) * std::exp(-D * n * n * pi * pi * t / (L * L));
    }
    return sum;
}

// Largest difference between a 1D field and the exact solution exact(x) in the cell centers.
template <typename F>
double largestError(const CFVTool::CellVariable &phi, const F &exact)
{
    const Eigen::VectorXd &x = phi.Domain.Cellcenters.X;
    double error = 0.0;
    for (Eigen::Index i = 0; i < x.size(); ++i)
    {
        error = std::max(error, std::abs(phi.Value(i + 1, 0) - exact(x(i))));
    }
    return error;
}

// Print an error and return true if it is below the limit.
inline bool check(const std::string &name, double error, double limit)
{
    const bool ok = error < limit;
    std::cout << name << ": " << error << (ok ? "" : "  TOO LARGE") << " (limit " << limit << ")\n";
    return ok;
}

#endif
