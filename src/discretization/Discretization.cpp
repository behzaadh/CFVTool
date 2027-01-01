/**
 * @file Discretization.cpp
 * @brief Finite-volume stencils for diffusion, convection, transient, and source terms.
 *
 * @details
 * Each operator loops over the interior cells and the mesh axes once. The geometry enters
 * only through `internal::GridGeometry`, so all meshes share one implementation. Formulas
 * match the MATLAB FVTool reference in `matlab/Discretization/` and `matlab/Calculus/`.
 *
 * Chapter: @ref discretization_operators.
 */

#include "discretization/Discretization.hpp"
#include "fields/FieldVariables.hpp"
#include "internal/FaceReconstruction.hpp"
#include "internal/GridGeometry.hpp"
#include "internal/SparseAssembly.hpp"

#include <algorithm>
#include <vector>

namespace CFVTool
{
    namespace
    {

        using internal::AxisStencil;
        using internal::cellData;
        using internal::faceComponent;
        using internal::faceData;
        using internal::GridGeometry;
        using internal::makeFaceVariable;

        /** @brief Matrix coefficients of one cell along one axis. */
        struct Coefficients
        {
            double lo, P, hi;
        };

        /**
         * @brief Assemble a matrix from per-axis coefficients.
         * @param coefficients Called as `coefficients(stencil, faceValueLo, faceValueHi)`.
         */
        template <typename F>
        SpMat assembleFluxOperator(const FaceVariable &faceField, F coefficients)
        {
            const GridGeometry g(faceField.Domain);
            const double *face[3] = {nullptr, nullptr, nullptr};
            for (int axis = 0; axis < g.rank; ++axis)
            {
                face[axis] = faceData(g, faceField, axis);
            }

            std::vector<Eigen::Triplet<double>> triplets;
            triplets.reserve((2 * g.rank + 1) * g.interiorSize());

            g.forEachCell([&](int i, int j, int k)
                          {
        double diagonal = 0.0;
        for (int axis = 0; axis < g.rank; ++axis) {
            const AxisStencil  s = g.stencil(axis, i, j, k);
            const Coefficients c = coefficients(s, face[axis][s.faceLo], face[axis][s.faceHi]);
            internal::addTriplet(triplets, s.P, s.lo, c.lo);
            internal::addTriplet(triplets, s.P, s.hi, c.hi);
            diagonal += c.P;
        }
        const auto row = g.cell(i, j, k);
        internal::addTriplet(triplets, row, row, diagonal); });

            const int size = static_cast<int>(g.paddedSize());
            return internal::fromTriplets(size, size, triplets);
        }

        /** @brief Diagonal matrix with `value(paddedIndex)` in the interior rows. */
        template <typename F>
        SpMat interiorDiagonal(const GridGeometry &g, F value)
        {
            std::vector<Eigen::Triplet<double>> triplets;
            triplets.reserve(g.interiorSize());
            g.forEachCell([&](int i, int j, int k)
                          {
        const auto row = g.cell(i, j, k);
        internal::addTriplet(triplets, row, row, value(row)); });
            const int size = static_cast<int>(g.paddedSize());
            return internal::fromTriplets(size, size, triplets);
        }

        /** @brief Vector with `value(paddedIndex)` in the interior rows and zero in the ghost rows. */
        template <typename F>
        VectorXd interiorVector(const GridGeometry &g, F value)
        {
            VectorXd v = VectorXd::Zero(g.paddedSize());
            g.forEachCell([&](int i, int j, int k)
                          {
        const auto row = g.cell(i, j, k);
        v(row)         = value(row); });
            return v;
        }

    } // namespace

    SpMat diffusionTerm(const FaceVariable &D)
    {
        return assembleFluxOperator(D, [](const AxisStencil &s, double Dlo, double Dhi)
                                    {
        const double lo = s.areaLo * Dlo / (s.scale * 0.5 * (s.wLo + s.wP));
        const double hi = s.areaHi * Dhi / (s.scale * 0.5 * (s.wP + s.wHi));
        return Coefficients{lo, -(lo + hi), hi}; });
    }

    SpMat convectionTerm(const FaceVariable &u)
    {
        // Face values are interpolated linearly between the two cell centres.
        return assembleFluxOperator(u, [](const AxisStencil &s, double ulo, double uhi)
                                    {
        const double lo = s.areaLo * ulo / (s.wLo + s.wP);
        const double hi = s.areaHi * uhi / (s.wP + s.wHi);
        return Coefficients{-lo * s.wP, hi * s.wHi - lo * s.wLo, hi * s.wP}; });
    }

    SpMat convectionUpwindTerm(const FaceVariable &u)
    {
        return assembleFluxOperator(u, [](const AxisStencil &s, double ulo, double uhi)
                                    {
        const double inLo  = s.areaLo * std::max(ulo, 0.0);
        const double outLo = s.areaLo * std::min(ulo, 0.0);
        const double inHi  = s.areaHi * std::min(uhi, 0.0);
        const double outHi = s.areaHi * std::max(uhi, 0.0);

        Coefficients c{-inLo, outHi - outLo, inHi};
        // Inflow through a domain boundary carries the boundary value (ghost + cell) / 2.
        if (s.atLo) {
            c.lo *= 0.5;
            c.P -= 0.5 * inLo;
        }
        if (s.atHi) {
            c.hi *= 0.5;
            c.P += 0.5 * inHi;
        }
        return c; });
    }

    VectorXd convectionTvdRHS(const FaceVariable &u, const CellVariable &phi, const std::string &limiter)
    {
        const GridGeometry g(u.Domain);
        const double *cells = cellData(g, phi);
        const FluxLimiter FL = fluxLimiter(limiter);

        FaceVariable flux = makeFaceVariable(g, u.Domain);
        for (int axis = 0; axis < g.rank; ++axis)
        {
            const double *velocity = faceData(g, u, axis);
            double *out = faceComponent(flux, axis).data();
            g.forEachFace(axis, [&](Eigen::Index f, Eigen::Index lo, Eigen::Index hi, int q, int, int)
                          { out[f] = velocity[f] * internal::tvdCorrection(cells, lo, hi, q, g.n[axis], velocity[f],
                                                                           g.width(axis), FL); });
        }
        return -divergenceTerm(flux);
    }

    std::tuple<SpMat, VectorXd>
    convectionTvdTerm(const FaceVariable &u, const CellVariable &phi, const std::string &limiter)
    {
        return std::make_tuple(convectionUpwindTerm(u), convectionTvdRHS(u, phi, limiter));
    }

    std::tuple<SpMat, VectorXd> transientTerm(const CellVariable &phi_old, double dt, double alfa)
    {
        const GridGeometry g(phi_old.Domain);
        const double *old = cellData(g, phi_old);
        return std::make_tuple(interiorDiagonal(g, [&](Eigen::Index)
                                                { return alfa / dt; }),
                               interiorVector(g, [&](Eigen::Index c)
                                              { return alfa * old[c] / dt; }));
    }

    std::tuple<SpMat, VectorXd> transientTerm(const CellVariable &phi_old, double dt, const CellVariable &alfa)
    {
        const GridGeometry g(phi_old.Domain);
        const double *old = cellData(g, phi_old);
        const double *a = cellData(g, alfa);
        return std::make_tuple(interiorDiagonal(g, [&](Eigen::Index c)
                                                { return a[c] / dt; }),
                               interiorVector(g, [&](Eigen::Index c)
                                              { return a[c] * old[c] / dt; }));
    }

    SpMat linearSourceTerm(const CellVariable &k)
    {
        const GridGeometry g(k.Domain);
        const double *value = cellData(g, k);
        return interiorDiagonal(g, [&](Eigen::Index c)
                                { return value[c]; });
    }

    SpMat linearSourceTerm(const MeshStructure &mesh, double beta)
    {
        return interiorDiagonal(GridGeometry(mesh), [&](Eigen::Index)
                                { return beta; });
    }

    VectorXd constantSourceTerm(const MeshStructure &mesh, double gamma)
    {
        return interiorVector(GridGeometry(mesh), [&](Eigen::Index)
                              { return gamma; });
    }

    VectorXd constantSourceTerm(const CellVariable &phi)
    {
        const GridGeometry g(phi.Domain);
        const double *value = cellData(g, phi);
        return interiorVector(g, [&](Eigen::Index c)
                              { return value[c]; });
    }

    FaceVariable gradientTerm(const CellVariable &phi)
    {
        const GridGeometry g(phi.Domain);
        const double *cells = cellData(g, phi);

        FaceVariable grad = makeFaceVariable(g, phi.Domain);
        for (int axis = 0; axis < g.rank; ++axis)
        {
            const VectorXd &w = g.width(axis);
            double *out = faceComponent(grad, axis).data();
            g.forEachFace(axis, [&](Eigen::Index f, Eigen::Index lo, Eigen::Index hi, int q, int i, int j)
                          { out[f] = (cells[hi] - cells[lo]) / (g.scale(axis, i, j) * 0.5 * (w[q] + w[q + 1])); });
        }
        return grad;
    }

    CellVector gradientCellTerm(const CellVariable &phi)
    {
        const GridGeometry g(phi.Domain);
        const FaceVariable atFaces = linearMean(phi);

        CellVector grad = createCellVector(phi.Domain, 0.0);
        MatrixXd *out[3] = {&grad.Xvalue, &grad.Yvalue, &grad.Zvalue};
        for (int axis = 0; axis < g.rank; ++axis)
        {
            const double *face = faceData(g, atFaces, axis);
            g.forEachCell([&](int i, int j, int k)
                          {
            const AxisStencil s = g.stencil(axis, i, j, k);
            out[axis]->data()[g.interior(i, j, k)] = (face[s.faceHi] - face[s.faceLo]) / (s.scale * s.wP); });
        }
        return grad;
    }

    VectorXd divergenceTerm(const FaceVariable &F)
    {
        const GridGeometry g(F.Domain);
        VectorXd rhs = VectorXd::Zero(g.paddedSize());
        for (int axis = 0; axis < g.rank; ++axis)
        {
            const double *flux = faceData(g, F, axis);
            g.forEachCell([&](int i, int j, int k)
                          {
            const AxisStencil s = g.stencil(axis, i, j, k);
            rhs(s.P) += s.areaHi * flux[s.faceHi] - s.areaLo * flux[s.faceLo]; });
        }
        return rhs;
    }

    CellVariable ddtTerm(const CellVariable &phi, const CellVariable &phi_old, double dt,
                         const BoundaryCondition &BC)
    {
        const MatrixXd diff = (interiorValues(phi) - interiorValues(phi_old)) / dt;
        return createCellVariable(phi.Domain, diff, &BC);
    }

} // namespace CFVTool
