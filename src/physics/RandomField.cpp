/**
 * @file RandomField.cpp
 * @brief Gaussian-filtered noise for permeability fields.
 */

#include "physics/RandomField.hpp"

#include <cmath>
#include <random>
#include <stdexcept>

namespace CFVTool
{
    namespace
    {

        /**
         * Circulant matrix of the Gaussian exp(-2 x^2 / cl^2), with x from -1/2 to 1/2. Multiplying
         * by it is the circular convolution that MATLAB evaluates with fft2 and ifft2.
         */
        MatrixXd gaussianFilter(int n, double cl)
        {
            VectorXd weight(n);
            for (int i = 0; i < n; ++i)
            {
                const double x = n > 1 ? static_cast<double>(i) / (n - 1) - 0.5 : 0.5;
                weight(i) = std::exp(-2.0 * x * x / (cl * cl));
            }
            MatrixXd C(n, n);
            for (int j = 0; j < n; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    C(i, j) = weight((i - j + n) % n);
                }
            }
            return C;
        }

    } // namespace

    MatrixXd field2d(const MatrixXd &normal, double k_avg, double V_dp, double clx, double cly)
    {
        if (normal.size() == 0 || k_avg <= 0.0 || V_dp < 0.0 || V_dp >= 1.0 || clx <= 0.0 || cly <= 0.0)
        {
            throw std::invalid_argument("field2d: needs cells, k_avg > 0, 0 <= V_dp < 1 and positive correlation lengths");
        }
        const int Nx = static_cast<int>(normal.rows());
        const int Ny = static_cast<int>(normal.cols());
        const double s = -std::log(1.0 - V_dp);
        const double mu = std::log(k_avg) - s * s / 2.0;

        // The Gaussian is a product of a function of x and one of y, so the filter is too.
        const double scale = 2.0 * s / std::sqrt(std::acos(-1.0) * Nx * Ny * clx * cly);
        const MatrixXd smooth = scale * gaussianFilter(Nx, clx) * normal * gaussianFilter(Ny, cly).transpose();
        return (mu + smooth.array()).exp().matrix();
    }

    MatrixXd field2d(int Nx, int Ny, double k_avg, double V_dp, double clx, double cly, unsigned seed)
    {
        if (Nx < 1 || Ny < 1)
        {
            throw std::invalid_argument("field2d: the number of cells must be positive");
        }
        // Box-Muller, because std::normal_distribution differs between compilers.
        std::mt19937 generator(seed);
        const auto uniform = [&]
        { return (generator() + 0.5) / 4294967296.0; };
        MatrixXd normal(Nx, Ny);
        for (Eigen::Index i = 0; i < normal.size(); ++i)
        {
            const double radius = std::sqrt(-2.0 * std::log(uniform()));
            normal.data()[i] = radius * std::cos(2.0 * std::acos(-1.0) * uniform());
        }
        return field2d(normal, k_avg, V_dp, clx, cly);
    }

} // namespace CFVTool
