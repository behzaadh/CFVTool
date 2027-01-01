// MATLAB: matlab/Examples/Advanced/pc_chalk.m and pc_sw_data.m
//
// Two ways to use measured capillary pressure of chalk in a simulation:
//
//   1. an interpolating curve with a continuous slope (modified Akima, as MATLAB makima)
//   2. a fit of   pc = cw ((sw-swc)/(1-swc))^(-1/labda) + co ((1-sw-sor)/(1-sor))^(-1/labda)
//
// MATLAB fits cw and co with lsqcurvefit and fminsearch. The model is linear in both, so here the
// fits are exact: least squares by QR, and the smallest sum of absolute errors by trying all curves
// through two of the points, one of which is always optimal.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>
#include <Eigen/Dense>

using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace
{

    // Cubic between the data points, with slopes that avoid overshoot at flat parts.
    class ModifiedAkima
    {
    public:
        ModifiedAkima(const VectorXd &x, const VectorXd &y) : x_(x), y_(y), slope_(x.size())
        {
            const Eigen::Index n = x.size();
            VectorXd d(n + 3); // slopes between the points, with two extra on both sides
            for (Eigen::Index i = 0; i + 1 < n; ++i)
            {
                d(i + 2) = (y(i + 1) - y(i)) / (x(i + 1) - x(i));
            }
            d(1) = 2.0 * d(2) - d(3);
            d(0) = 2.0 * d(1) - d(2);
            d(n + 1) = 2.0 * d(n) - d(n - 1);
            d(n + 2) = 2.0 * d(n + 1) - d(n);

            const auto weight = [&d](Eigen::Index i)
            { return std::fabs(d(i + 1) - d(i)) + 0.5 * std::fabs(d(i + 1) + d(i)); };
            for (Eigen::Index i = 0; i < n; ++i)
            {
                const double left = weight(i + 2), right = weight(i);
                slope_(i) = left + right > 0.0 ? (left * d(i + 1) + right * d(i + 2)) / (left + right) : 0.0;
            }
        }

        double value(double x) const
        {
            const Piece p = piece(x);
            return p.y0 + p.s * (p.m0 + p.s * (p.c + p.s * p.d));
        }
        double derivative(double x) const
        {
            const Piece p = piece(x);
            return p.m0 + p.s * (2.0 * p.c + 3.0 * p.s * p.d);
        }

    private:
        struct Piece
        {
            double s, y0, m0, c, d;
        };
        Piece piece(double x) const
        {
            const auto next = std::upper_bound(x_.data() + 1, x_.data() + x_.size() - 1, x);
            const Eigen::Index i = next - x_.data() - 1;
            const double h = x_(i + 1) - x_(i), mean = (y_(i + 1) - y_(i)) / h;
            return {x - x_(i), y_(i), slope_(i), (3.0 * mean - 2.0 * slope_(i) - slope_(i + 1)) / h,
                    (slope_(i) + slope_(i + 1) - 2.0 * mean) / (h * h)};
        }

        VectorXd x_, y_, slope_;
    };

    constexpr double swc = 0.0789, sor = 0.2529, labda = 2.4;

    Eigen::RowVector2d model(double sw)
    {
        return {std::pow((sw - swc) / (1.0 - swc), -1.0 / labda), std::pow((1.0 - sw - sor) / (1.0 - sor), -1.0 / labda)};
    }

} // namespace

int main()
{
    // Cretaceous chalk, water saturation and capillary pressure [Pa].
    VectorXd sw(6), pc(6);
    sw << 0.079, 0.1, 0.3, 0.54, 0.68, 0.747;
    pc << 0.1, 0.02, 0.015, 0.0, -0.4, -0.7;
    pc *= 1e5;
    const Eigen::Index n = sw.size();

    // 1. Interpolation, after linear extrapolation of the data to sw = 0 and sw = 1.
    VectorXd x(n + 2), y(n + 2);
    x << 0.0, sw, 1.0;
    y << pc(0) - sw(0) * (pc(1) - pc(0)) / (sw(1) - sw(0)), pc,
        pc(n - 1) + (1.0 - sw(n - 1)) * (pc(n - 1) - pc(n - 2)) / (sw(n - 1) - sw(n - 2));
    const ModifiedAkima curve(x, y);

    // 2. Fits of cw and co.
    MatrixXd A(n, 2);
    for (Eigen::Index i = 0; i < n; ++i)
    {
        A.row(i) = model(sw(i));
    }
    const Eigen::Vector2d leastSquares = A.colPivHouseholderQr().solve(pc);

    Eigen::Vector2d leastAbsolute = leastSquares;
    double smallest = (A * leastSquares - pc).lpNorm<1>();
    for (Eigen::Index i = 0; i < n; ++i)
    {
        for (Eigen::Index j = i + 1; j < n; ++j)
        {
            Eigen::Matrix2d two;
            two << A.row(i), A.row(j);
            const Eigen::Vector2d c = two.fullPivLu().solve(Eigen::Vector2d(pc(i), pc(j)));
            const double sum = (A * c - pc).lpNorm<1>();
            if (sum < smallest)
            {
                smallest = sum;
                leastAbsolute = c;
            }
        }
    }

    std::ofstream file("output/capillary_pressure_fit.csv");
    file.precision(10);
    file << "sw,pc_interpolated,dpc_dsw,pc_least_squares,pc_least_absolute\n";
    for (int i = 0; i <= 500; ++i)
    {
        const double s = sw(0) + (sw(n - 1) - sw(0)) * i / 500.0;
        file << s << ',' << curve.value(s) << ',' << curve.derivative(s) << ',' << model(s).dot(leastSquares) << ','
             << model(s).dot(leastAbsolute) << '\n';
    }

    std::cout << "least squares:          cw = " << leastSquares(0) << " Pa, co = " << leastSquares(1)
              << " Pa, root mean square error " << (A * leastSquares - pc).norm() / std::sqrt(double(n)) << " Pa\n"
              << "least absolute errors:  cw = " << leastAbsolute(0) << " Pa, co = " << leastAbsolute(1)
              << " Pa, mean absolute error " << smallest / n << " Pa\n";

    double largest = 0.0;
    for (Eigen::Index i = 0; i < n; ++i)
    {
        largest = std::max(largest, std::fabs(curve.value(sw(i)) - pc(i)));
    }
    if (largest > 1e-8)
    {
        std::cerr << "capillary_pressure_fit: the curve misses the data by " << largest << " Pa\n";
        return 1;
    }
    return 0;
}
