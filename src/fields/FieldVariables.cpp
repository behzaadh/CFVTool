/**
 * @file FieldVariables.cpp
 * @brief Ghost-cell padding, field factories, and harmonic/upwind face averaging.
 *
 * @details
 * `cellBoundary` solves the Robin relation for ghost values.
 * `harmonicMean` implements flux-continuous \f$D_f\f$ at material interfaces.
 *
 * Chapter: @ref fields.
 */

#include "fields/FieldVariables.hpp"
#include "internal/FaceReconstruction.hpp"
#include "internal/GridGeometry.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace CFVTool
{

    using internal::cellData;
    using internal::faceComponent;
    using internal::faceData;
    using internal::GridGeometry;
    using internal::Index;
    using internal::makeFaceVariable;
    using internal::withGeometry;

    CellVariable::CellVariable(const MeshStructure &domain, const MatrixXd &value)
        : Domain(domain), Value(value)
    {
    }

    FaceVariable::FaceVariable(const MeshStructure &domain,
                               const MatrixXd &xvalue,
                               const MatrixXd &yvalue,
                               const MatrixXd &zvalue)
        : Domain(domain), Xvalue(xvalue), Yvalue(yvalue), Zvalue(zvalue)
    {
    }

    CellVector::CellVector(const MeshStructure &domain,
                           const MatrixXd &xvalue,
                           const MatrixXd &yvalue,
                           const MatrixXd &zvalue)
        : Domain(domain), Xvalue(xvalue), Yvalue(yvalue), Zvalue(zvalue)
    {
    }

    MatrixXd cellBoundary(const MatrixXd &phi, const BoundaryCondition &BC)
    {
        const GridGeometry g(BC.Domain);
        if (phi.size() != g.interiorSize())
        {
            throw std::invalid_argument("cellBoundary: expected one value per interior cell");
        }
        internal::checkBoundarySizes(g, BC);

        MatrixXd result = MatrixXd::Zero(g.paddedRows(), g.paddedCols());
        double *out = result.data();
        const double *in = phi.data();
        g.forEachCell([&](int i, int j, int k)
                      { out[g.cell(i, j, k)] = in[g.interior(i, j, k)]; });

        const sBC *low[3] = {&BC.Left, &BC.Bottom, &BC.Back};
        const sBC *high[3] = {&BC.Right, &BC.Top, &BC.Front};

        withGeometry(BC.Domain, [&](const auto &g)
                     { g.forEachAxis([&](auto axis)
                                     {
            const sBC &lo = *low[axis];
            const sBC &hi = *high[axis];
            const bool periodic = lo.Periodic || hi.Periodic;
            const Index span = (g.n[axis] - 1) * g.stride[axis];

            g.forEachCell([&](int i, int j, int k) {
                const int q = g.along(axis, i, j, k);
                // Row and column of this face in the A, B, C arrays.
                const int row = axis == 0 ? j : i;
                const int col = axis == 2 ? j : k;

                if (q == 0) {
                    const Index cell  = g.cell(i, j, k);
                    const Index ghost = cell - g.stride[axis];
                    if (periodic) {
                        out[ghost] = out[cell + span];
                    } else {
                        const double slope = lo.A(row, col) / (g.width(axis)[0] * g.scale(axis, i, j));
                        const double half  = lo.B(row, col) / 2.0;
                        out[ghost] = (lo.C(row, col) - out[cell] * (half + slope)) / (half - slope);
                    }
                }
                if (q == g.n[axis] - 1) {
                    const Index cell  = g.cell(i, j, k);
                    const Index ghost = cell + g.stride[axis];
                    if (periodic) {
                        out[ghost] = out[cell - span];
                    } else {
                        const double slope =
                            hi.A(row, col) / (g.width(axis)[g.n[axis] + 1] * g.scale(axis, i, j));
                        const double half = hi.B(row, col) / 2.0;
                        out[ghost] = (hi.C(row, col) - out[cell] * (half - slope)) / (half + slope);
                    }
                }
            }); }); });
        return result;
    }

    CellVariable createCellVariable(const MeshStructure &mesh,
                                    const MatrixXd &cellval,
                                    const BoundaryCondition *BC)
    {
        const GridGeometry g(mesh);
        if (cellval.rows() == g.paddedRows() && cellval.cols() == g.paddedCols())
        {
            return CellVariable(mesh, cellval);
        }

        MatrixXd interior;
        if (cellval.size() == 1)
        {
            interior = MatrixXd::Constant(g.interiorRows(), g.interiorCols(), cellval(0, 0));
        }
        else if (cellval.rows() == g.interiorRows() && cellval.cols() == g.interiorCols())
        {
            interior = cellval;
        }
        else
        {
            throw std::invalid_argument("createCellVariable: values do not match the mesh size");
        }
        return CellVariable(mesh, cellBoundary(interior, BC ? *BC : createBC(mesh)));
    }

    CellVariable createCellVariable(const MeshStructure &mesh,
                                    double cellval,
                                    const BoundaryCondition *BC)
    {
        return createCellVariable(mesh, MatrixXd::Constant(1, 1, cellval), BC);
    }

    FaceVariable createFaceVariable(const MeshStructure &mesh, double val)
    {
        const GridGeometry g(mesh);
        FaceVariable f = makeFaceVariable(g, mesh);
        for (int axis = 0; axis < g.rank; ++axis)
        {
            faceComponent(f, axis).setConstant(val);
        }
        return f;
    }

    CellVector createCellVector(const MeshStructure &mesh, double x, double y, double z)
    {
        const GridGeometry g(mesh);
        const auto constant = [&](double v)
        {
            return MatrixXd(MatrixXd::Constant(g.n[0], static_cast<Index>(g.n[1]) * g.n[2], v));
        };
        return CellVector(mesh, constant(x),
                          g.rank > 1 ? constant(y) : MatrixXd(),
                          g.rank > 2 ? constant(z) : MatrixXd());
    }

    namespace
    {

        // MATLAB arithmeticMean uses (dx_left*phi_left + dx_right*phi_right)/(dx_left+dx_right).
        double weightedAvg(double a, double b, double wa, double wb)
        {
            const double denom = wa + wb;
            if (std::fabs(denom) < 1e-300)
            {
                return 0.5 * (a + b);
            }
            return (wa * a + wb * b) / denom;
        }

        /** @brief Face field from `pair(phiLo, phiHi, widthLo, widthHi)`. */
        template <typename Pair>
        FaceVariable faceMean(const CellVariable &phi, Pair pair)
        {
            const GridGeometry g(phi.Domain);
            const double *cells = cellData(g, phi);

            FaceVariable result = makeFaceVariable(g, phi.Domain);
            withGeometry(phi.Domain, [&](const auto &g)
                         { g.forEachAxis([&](auto axis)
                                         {
                const VectorXd &w = g.width(axis);
                double *out = faceComponent(result, axis).data();
                g.forEachFace(axis, [&](Index f, Index lo, Index hi, int q, int, int) {
                    out[f] = pair(cells[lo], cells[hi], w[q], w[q + 1]);
                }); }); });
            return result;
        }

        /** @brief Face field from `value(cells, lo, hi, q, n, velocity, widths)`. */
        template <typename Value>
        FaceVariable upwindedMean(const CellVariable &phi, const FaceVariable &u, Value value)
        {
            const GridGeometry g(phi.Domain);
            const double *cells = cellData(g, phi);

            FaceVariable result = makeFaceVariable(g, phi.Domain);
            withGeometry(phi.Domain, [&](const auto &g)
                         { g.forEachAxis([&](auto axis)
                                         {
                const double *velocity = faceData(g, u, axis);
                double *out = faceComponent(result, axis).data();
                g.forEachFace(axis, [&](Index f, Index lo, Index hi, int q, int, int) {
                    out[f] = value(cells, lo, hi, q, g.n[axis], velocity[f], g.width(axis));
                }); }); });
            return result;
        }

    } // namespace

    FaceVariable harmonicMean(const CellVariable &phi)
    {
        return faceMean(phi, [](double a, double b, double da, double db)
                        {
        const double denom = db * a + da * b;
        return std::fabs(denom) < 1e-30 ? 0.0 : a * b * (da + db) / denom; });
    }

    FluxLimiter fluxLimiter(const std::string &name)
    {
        // Here r is the upstream difference divided by the downstream difference, and psi multiplies the
        // downstream difference. CHARM, HCUS, HQUICK, Koren and smart are usually published for 1 / r.
        // They are converted with r * psi(1 / r); without that, their face values can overshoot and Koren
        // is not third-order accurate. MATLAB FVTool uses the published formulas.
        static const std::pair<const char *, double (*)(double)> limiters[] = {
            {"SUPERBEE", [](double r)
             { return std::max(0.0, std::max(std::min(2.0 * r, 1.0), std::min(r, 2.0))); }},
            {"MinMod", [](double r)
             { return (r > 0.0) ? std::min(r, 1.0) : 0.0; }},
            {"VanLeer", [](double r)
             { return (r + std::fabs(r)) / (1.0 + std::fabs(r)); }},
            {"VanAlbada1", [](double r)
             { return (r + r * r) / (1.0 + r * r); }},
            {"VanAlbada2", [](double r)
             { return 2.0 * r / (1.0 + r * r); }},
            {"MUSCL", [](double r)
             { return std::max(0.0, std::min(2.0 * r, std::min(0.5 * (1.0 + r), 2.0))); }},
            {"Koren", [](double r)
             { return std::max(0.0, std::min(2.0 * r, std::min((2.0 + r) / 3.0, 2.0))); }},
            {"QUICK", [](double r)
             { return std::max(0.0, std::min(2.0, std::min(2.0 * r, (3.0 + r) / 4.0))); }},
            {"UMIST", [](double r)
             {
                 return std::max(0.0, std::min(2.0, std::min(2.0 * r, std::min((1.0 + 3.0 * r) / 4.0, (3.0 + r) / 4.0))));
             }},
            {"Osher", [](double r)
             { return std::max(0.0, std::min(r, 1.5)); }},
            {"Sweby", [](double r)
             { return std::max(0.0, std::max(std::min(1.5 * r, 1.0), std::min(r, 1.5))); }},
            {"CHARM", [](double r)
             { return (r > 0.0) ? r * (r + 3.0) / ((r + 1.0) * (r + 1.0)) : 0.0; }},
            {"HCUS", [](double r)
             { return (r > 0.0) ? 3.0 * r / (2.0 * r + 1.0) : 0.0; }},
            {"HQUICK", [](double r)
             { return (r > 0.0) ? 4.0 * r / (3.0 * r + 1.0) : 0.0; }},
            {"ospre", [](double r)
             { return 1.5 * r * (r + 1.0) / (r * (r + 1.0) + 1.0); }},
            {"smart", [](double r)
             { return std::max(0.0, std::min(2.0, std::min(0.75 + 0.25 * r, 4.0 * r))); }}};

        // Upper and lower case are the same, as in MATLAB.
        const auto lower = [](std::string text)
        {
            std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c)
                           { return static_cast<char>(std::tolower(c)); });
            return text;
        };
        std::string known;
        for (const auto &[limiter, psi] : limiters)
        {
            if (lower(name) == lower(limiter))
            {
                return psi;
            }
            known += std::string(known.empty() ? "" : ", ") + limiter;
        }
        throw std::invalid_argument("fluxLimiter: unknown limiter \"" + name + "\". Available: " + known);
    }

    FaceVariable arithmeticMean(const CellVariable &phi)
    {
        return faceMean(phi, [](double a, double b, double da, double db)
                        { return weightedAvg(a, b, da, db); });
    }

    FaceVariable geometricMean(const CellVariable &phi)
    {
        return faceMean(phi, [](double a, double b, double da, double db)
                        { return std::exp(weightedAvg(std::log(a), std::log(b), da, db)); });
    }

    FaceVariable linearMean(const CellVariable &phi)
    {
        // Distance weighting swaps the cell-size weights (closer cell weighted more).
        return faceMean(phi, [](double a, double b, double da, double db)
                        { return weightedAvg(a, b, db, da); });
    }

    FaceVariable upwindMean(const CellVariable &phi, const FaceVariable &u)
    {
        return upwindedMean(phi, u, [](const double *c, Index lo, Index hi, int q, int n, double v, const VectorXd &)
                            { return internal::upwindValue(c, lo, hi, q, n, v); });
    }

    FaceVariable tvdMean(const CellVariable &phi, const FaceVariable &u, const std::string &limiter)
    {
        const FluxLimiter FL = fluxLimiter(limiter);
        return upwindedMean(phi, u, [&](const double *c, Index lo, Index hi, int q, int n, double v, const VectorXd &w)
                            { return internal::upwindValue(c, lo, hi, q, n, v) +
                                     internal::tvdCorrection(c, lo, hi, q, n, v, w, FL); });
    }

    MatrixXd interiorValues(const CellVariable &phi)
    {
        const GridGeometry g(phi.Domain);
        const double *cells = cellData(g, phi);
        MatrixXd result(g.interiorRows(), g.interiorCols());
        double *out = result.data();
        g.forEachCell([&](int i, int j, int k)
                      { out[g.interior(i, j, k)] = cells[g.cell(i, j, k)]; });
        return result;
    }

    CellVariable cellVolume(const MeshStructure &mesh)
    {
        const GridGeometry g(mesh);
        MatrixXd volume(g.interiorRows(), g.interiorCols());
        double *out = volume.data();
        withGeometry(mesh, [&](const auto &g)
                     { g.forEachCell([&](int i, int j, int k)
                                     { out[g.interior(i, j, k)] = g.volume(i, j, k); }); });
        return createCellVariable(mesh, volume);
    }

    double domainInt(const CellVariable &phi)
    {
        const GridGeometry g(phi.Domain);
        const double *cells = cellData(g, phi);
        double sum = 0.0;
        withGeometry(phi.Domain, [&](const auto &g)
                     { g.forEachCell([&](int i, int j, int k)
                                     { sum += g.volume(i, j, k) * cells[g.cell(i, j, k)]; }); });
        return sum;
    }

} // namespace CFVTool
