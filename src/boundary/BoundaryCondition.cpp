/**
 * @file BoundaryCondition.cpp
 * @brief Assembly of \f$\mathbf{M}_{bc}\f$ and \f$\mathbf{b}_{bc}\f$ from Robin BC data.
 *
 * @details
 * For each boundary ghost cell, adds stencil rows enforcing
 * \f$A\,\partial\phi/\partial x + B\,\phi = C\f$. Corner cells in 2D/3D receive
 * combined coefficients. Uses `lin2D` / `lin3D` and @ref sparse_assembly.
 *
 * Theory: @ref boundary_conditions.
 */

#include "cfvtool.h"
#include "internal/GridGeometry.hpp"
#include "internal/SparseAssembly.hpp"
#include "internal/GridIndex.hpp"

#include <algorithm>
#include <vector>

namespace CFVTool
{
    namespace
    {

        using Eigen::Index;
        using internal::addTriplet;
        using internal::fromTriplets;
        using internal::lin2D;

        double cornerScale2D(const sBC &top, double dy_end)
        {
            double maxVal = 0.0;
            for (Eigen::Index k = 0; k < top.B.rows(); ++k)
            {
                maxVal = std::max(maxVal, top.B(k, 0) / 2.0 + top.A(k, 0) / dy_end);
            }
            return maxVal;
        }

        double cornerScaleRadial2D(const sBC &top, const VectorXd &rp, double dtetta_end)
        {
            double maxVal = 0.0;
            for (Eigen::Index k = 0; k < top.B.rows(); ++k)
            {
                maxVal = std::max(maxVal, top.B(k, 0) / 2.0 + top.A(k, 0) / (dtetta_end * rp[k]));
            }
            return maxVal;
        }

        void assembleTopBottom2D(const BoundaryCondition &BC, unsigned int Nx, unsigned int Ny,
                                 double dy_1, double dy_end,
                                 std::vector<Eigen::Triplet<double>> &triplets, VectorXd &BCRHS)
        {
            if (!BC.Top.Periodic && !BC.Bottom.Periodic)
            {
                const Index jTop = static_cast<Index>(Ny + 1);
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jTop, Nx);
                    addTriplet(triplets, idx, idx,
                               BC.Top.B(i - 1, 0) / 2.0 + BC.Top.A(i - 1, 0) / dy_end);
                    addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx),
                               BC.Top.B(i - 1, 0) / 2.0 - BC.Top.A(i - 1, 0) / dy_end);
                    BCRHS[idx] = BC.Top.C(i - 1, 0);
                }
                const Index jBot = 0;
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jBot, Nx);
                    addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx),
                               -(BC.Bottom.B(i - 1, 0) / 2.0 + BC.Bottom.A(i - 1, 0) / dy_1));
                    addTriplet(triplets, idx, idx,
                               -(BC.Bottom.B(i - 1, 0) / 2.0 - BC.Bottom.A(i - 1, 0) / dy_1));
                    BCRHS[idx] = -BC.Bottom.C(i - 1, 0);
                }
            }
            else
            {
                const Index jTop = static_cast<Index>(Ny + 1);
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jTop, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(i, 0, Nx), dy_end / dy_1);
                    addTriplet(triplets, idx, lin2D(i, 1, Nx), -dy_end / dy_1);
                    BCRHS[idx] = 0.0;
                }
                const Index jBot = 0;
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jBot, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx), 1.0);
                    addTriplet(triplets, idx, lin2D(i, Ny, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(i, Ny + 1, Nx), -1.0);
                    BCRHS[idx] = 0.0;
                }
            }
        }

        void assembleLeftRight2D(const BoundaryCondition &BC, unsigned int Nx, unsigned int Ny,
                                 double dx_1, double dx_end,
                                 std::vector<Eigen::Triplet<double>> &triplets, VectorXd &BCRHS)
        {
            if (!BC.Right.Periodic && !BC.Left.Periodic)
            {
                const Index iRight = static_cast<Index>(Nx + 1);
                for (Index j = 1; j <= static_cast<Index>(Ny); ++j)
                {
                    const Index idx = lin2D(iRight, j, Nx);
                    addTriplet(triplets, idx, idx,
                               BC.Right.B(j - 1, 0) / 2.0 + BC.Right.A(j - 1, 0) / dx_end);
                    addTriplet(triplets, idx, lin2D(iRight - 1, j, Nx),
                               BC.Right.B(j - 1, 0) / 2.0 - BC.Right.A(j - 1, 0) / dx_end);
                    BCRHS[idx] = BC.Right.C(j - 1, 0);
                }
                const Index iLeft = 0;
                for (Index j = 1; j <= static_cast<Index>(Ny); ++j)
                {
                    const Index idx = lin2D(iLeft, j, Nx);
                    addTriplet(triplets, idx, lin2D(iLeft + 1, j, Nx),
                               -(BC.Left.B(j - 1, 0) / 2.0 + BC.Left.A(j - 1, 0) / dx_1));
                    addTriplet(triplets, idx, idx,
                               -(BC.Left.B(j - 1, 0) / 2.0 - BC.Left.A(j - 1, 0) / dx_1));
                    BCRHS[idx] = -BC.Left.C(j - 1, 0);
                }
            }
            else
            {
                const Index iRight = static_cast<Index>(Nx + 1);
                for (Index j = 1; j <= static_cast<Index>(Ny); ++j)
                {
                    const Index idx = lin2D(iRight, j, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(iRight - 1, j, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(0, j, Nx), dx_end / dx_1);
                    addTriplet(triplets, idx, lin2D(1, j, Nx), -dx_end / dx_1);
                    BCRHS[idx] = 0.0;
                }
                const Index iLeft = 0;
                for (Index j = 1; j <= static_cast<Index>(Ny); ++j)
                {
                    const Index idx = lin2D(iLeft, j, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(iLeft + 1, j, Nx), 1.0);
                    addTriplet(triplets, idx, lin2D(Nx, j, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(Nx + 1, j, Nx), -1.0);
                    BCRHS[idx] = 0.0;
                }
            }
        }

        void assembleTopBottomRadial2D(const BoundaryCondition &BC, unsigned int Nx, unsigned int Ntetta,
                                       const VectorXd &rp, double dtetta_1, double dtetta_end,
                                       std::vector<Eigen::Triplet<double>> &triplets, VectorXd &BCRHS)
        {
            if (!BC.Top.Periodic && !BC.Bottom.Periodic)
            {
                const Index jTop = static_cast<Index>(Ntetta + 1);
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jTop, Nx);
                    const double denom = dtetta_end * rp(i - 1);
                    addTriplet(triplets, idx, idx,
                               BC.Top.B(i - 1, 0) / 2.0 + BC.Top.A(i - 1, 0) / denom);
                    addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx),
                               BC.Top.B(i - 1, 0) / 2.0 - BC.Top.A(i - 1, 0) / denom);
                    BCRHS[idx] = BC.Top.C(i - 1, 0);
                }
                const Index jBot = 0;
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jBot, Nx);
                    const double denom = dtetta_1 * rp(i - 1);
                    addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx),
                               -(BC.Bottom.B(i - 1, 0) / 2.0 + BC.Bottom.A(i - 1, 0) / denom));
                    addTriplet(triplets, idx, idx,
                               -(BC.Bottom.B(i - 1, 0) / 2.0 - BC.Bottom.A(i - 1, 0) / denom));
                    BCRHS[idx] = -BC.Bottom.C(i - 1, 0);
                }
            }
            else
            {
                const Index jTop = static_cast<Index>(Ntetta + 1);
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jTop, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(i, 0, Nx), dtetta_end / dtetta_1);
                    addTriplet(triplets, idx, lin2D(i, 1, Nx), -dtetta_end / dtetta_1);
                    BCRHS[idx] = 0.0;
                }
                const Index jBot = 0;
                for (Index i = 1; i <= static_cast<Index>(Nx); ++i)
                {
                    const Index idx = lin2D(i, jBot, Nx);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx), 1.0);
                    addTriplet(triplets, idx, lin2D(i, Ntetta, Nx), -1.0);
                    addTriplet(triplets, idx, lin2D(i, Ntetta + 1, Nx), -1.0);
                    BCRHS[idx] = 0.0;
                }
            }
        }

    } // namespace

    sBC::sBC(MatrixXd &a, MatrixXd &b, MatrixXd &c, bool &periodic)
    {
        A = a;
        B = b;
        C = c;
        Periodic = periodic;
    }

    BoundaryCondition::BoundaryCondition(MeshStructure &domain,
                                         sBC &left,
                                         sBC &right,
                                         sBC &bottom,
                                         sBC &top,
                                         sBC &back,
                                         sBC &front)
    {
        Domain = domain;
        Left = left;
        Right = right;
        Bottom = bottom;
        Top = top;
        Back = back;
        Front = front;
    }

    BoundaryCondition createBC(const MeshStructure &m)
    {
        const double d = m.Dimension;
        if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D))
        {
            return createBC1D(m);
        }
        if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D) || dimIs(d, eRadial_2D))
        {
            return createBC2D(m);
        }
        if (dimIs(d, eCartesian_3D) || dimIs(d, eCylindrical_3D) || dimIs(d, eSpherical_3D))
        {
            return createBC3D(m);
        }
        return BoundaryCondition();
    }

    BoundaryCondition createBC1D(const MeshStructure &m)
    {
        BoundaryCondition BC;
        BC.Domain = m;
        BC.Right.A.resize(1, 1);
        BC.Right.A << 1;
        BC.Right.B.resize(1, 1);
        BC.Right.B << 0;
        BC.Right.C.resize(1, 1);
        BC.Right.C << 0;
        BC.Right.Periodic = false;
        BC.Left.A.resize(1, 1);
        BC.Left.A << 1;
        BC.Left.B.resize(1, 1);
        BC.Left.B << 0;
        BC.Left.C.resize(1, 1);
        BC.Left.C << 0;
        BC.Left.Periodic = false;
        return BC;
    }

    BoundaryCondition createBC2D(const MeshStructure &m)
    {
        BoundaryCondition BC;
        const auto Nx = m.Dims[0];
        const auto Ny = m.Dims[1];
        BC.Domain = m;
        BC.Top.A = MatrixXd::Ones(Nx, 1);
        BC.Top.B = MatrixXd::Zero(Nx, 1);
        BC.Top.C = MatrixXd::Zero(Nx, 1);
        BC.Top.Periodic = false;
        BC.Bottom.A = MatrixXd::Ones(Nx, 1);
        BC.Bottom.B = MatrixXd::Zero(Nx, 1);
        BC.Bottom.C = MatrixXd::Zero(Nx, 1);
        BC.Bottom.Periodic = false;
        BC.Right.A = MatrixXd::Ones(Ny, 1);
        BC.Right.B = MatrixXd::Zero(Ny, 1);
        BC.Right.C = MatrixXd::Zero(Ny, 1);
        BC.Right.Periodic = false;
        BC.Left.A = MatrixXd::Ones(Ny, 1);
        BC.Left.B = MatrixXd::Zero(Ny, 1);
        BC.Left.C = MatrixXd::Zero(Ny, 1);
        BC.Left.Periodic = false;
        return BC;
    }

    BoundaryCondition createBC3D(const MeshStructure &m)
    {
        BoundaryCondition BC;
        const auto Nx = m.Dims[0];
        const auto Ny = m.Dims[1];
        const auto Nz = m.Dims[2];
        BC.Domain = m;
        BC.Top.A = MatrixXd::Ones(Nx, Nz);
        BC.Top.B = MatrixXd::Zero(Nx, Nz);
        BC.Top.C = MatrixXd::Zero(Nx, Nz);
        BC.Top.Periodic = false;
        BC.Bottom.A = MatrixXd::Ones(Nx, Nz);
        BC.Bottom.B = MatrixXd::Zero(Nx, Nz);
        BC.Bottom.C = MatrixXd::Zero(Nx, Nz);
        BC.Bottom.Periodic = false;
        BC.Right.A = MatrixXd::Ones(Ny, Nz);
        BC.Right.B = MatrixXd::Zero(Ny, Nz);
        BC.Right.C = MatrixXd::Zero(Ny, Nz);
        BC.Right.Periodic = false;
        BC.Left.A = MatrixXd::Ones(Ny, Nz);
        BC.Left.B = MatrixXd::Zero(Ny, Nz);
        BC.Left.C = MatrixXd::Zero(Ny, Nz);
        BC.Left.Periodic = false;
        BC.Front.A = MatrixXd::Ones(Nx, Ny);
        BC.Front.B = MatrixXd::Zero(Nx, Ny);
        BC.Front.C = MatrixXd::Zero(Nx, Ny);
        BC.Front.Periodic = false;
        BC.Back.A = MatrixXd::Ones(Nx, Ny);
        BC.Back.B = MatrixXd::Zero(Nx, Ny);
        BC.Back.C = MatrixXd::Zero(Nx, Ny);
        BC.Back.Periodic = false;
        return BC;
    }

    std::tuple<SpMat, VectorXd> boundaryCondition(const BoundaryCondition &BC)
    {
        const double d = BC.Domain.Dimension;
        if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D))
        {
            return boundaryCondition1D(BC);
        }
        if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D))
        {
            return boundaryCondition2D(BC);
        }
        if (dimIs(d, eRadial_2D))
        {
            return boundaryConditionRadial2D(BC);
        }
        return boundaryCondition3D(BC);
    }

    std::tuple<SpMat, VectorXd> boundaryCondition1D(const BoundaryCondition &BC)
    {
        internal::checkBoundarySizes(internal::GridGeometry(BC.Domain), BC);

        const auto Nx = BC.Domain.Dims[0];
        const double dx_1 = BC.Domain.Cellsize.X[0];
        const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
        const int n = Nx + 2;

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(8);
        VectorXd BCRHS = VectorXd::Zero(n);

        if (!BC.Right.Periodic || !BC.Left.Periodic)
        {
            const int iRight = n - 1;
            addTriplet(triplets, iRight, iRight, BC.Right.B(0, 0) / 2.0 + BC.Right.A(0, 0) / dx_end);
            addTriplet(triplets, iRight, iRight - 1,
                       BC.Right.B(0, 0) / 2.0 - BC.Right.A(0, 0) / dx_end);
            BCRHS[iRight] = BC.Right.C(0, 0);

            const int iLeft = 0;
            addTriplet(triplets, iLeft, iLeft + 1,
                       -(BC.Left.B(0, 0) / 2.0 + BC.Left.A(0, 0) / dx_1));
            addTriplet(triplets, iLeft, iLeft,
                       -(BC.Left.B(0, 0) / 2.0 - BC.Left.A(0, 0) / dx_1));
            BCRHS[iLeft] = -BC.Left.C(0, 0);
        }
        else
        {
            const int iRight = n - 1;
            addTriplet(triplets, iRight, iRight, 1.0);
            addTriplet(triplets, iRight, iRight - 1, -1.0);
            addTriplet(triplets, iRight, 0, dx_end / dx_1);
            addTriplet(triplets, iRight, 1, -dx_end / dx_1);
            BCRHS[iRight] = 0.0;

            const int iLeft = 0;
            addTriplet(triplets, iLeft, iLeft, 1.0);
            addTriplet(triplets, iLeft, iLeft + 1, 1.0);
            addTriplet(triplets, iLeft, Nx, -1.0);
            addTriplet(triplets, iLeft, Nx + 1, -1.0);
            BCRHS[iLeft] = 0.0;
        }

        return std::make_tuple(fromTriplets(n, n, triplets), BCRHS);
    }

    std::tuple<SpMat, VectorXd> boundaryCondition2D(const BoundaryCondition &BC)
    {
        internal::checkBoundarySizes(internal::GridGeometry(BC.Domain), BC);

        const unsigned int Nx = BC.Domain.Dims[0];
        const unsigned int Ny = BC.Domain.Dims[1];
        const int nTotal = static_cast<int>((Nx + 2) * (Ny + 2));
        const double dx_1 = BC.Domain.Cellsize.X[0];
        const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
        const double dy_1 = BC.Domain.Cellsize.Y[0];
        const double dy_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(8 * (Nx + Ny + 2));
        VectorXd BCRHS = VectorXd::Zero(nTotal);

        const double cornerVal = cornerScale2D(BC.Top, dy_end);
        for (int c = 0; c < 4; ++c)
        {
            const Index idx = BC.Domain.Corners[c] - 1;
            addTriplet(triplets, idx, idx, cornerVal);
        }

        assembleTopBottom2D(BC, Nx, Ny, dy_1, dy_end, triplets, BCRHS);
        assembleLeftRight2D(BC, Nx, Ny, dx_1, dx_end, triplets, BCRHS);

        return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
    }

    std::tuple<SpMat, VectorXd> boundaryConditionRadial2D(const BoundaryCondition &BC)
    {
        internal::checkBoundarySizes(internal::GridGeometry(BC.Domain), BC);

        const unsigned int Nx = BC.Domain.Dims[0];
        const unsigned int Ntetta = BC.Domain.Dims[1];
        const int nTotal = static_cast<int>((Nx + 2) * (Ntetta + 2));
        const double dx_1 = BC.Domain.Cellsize.X[0];
        const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
        const double dt_1 = BC.Domain.Cellsize.Y[0];
        const double dt_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];
        const VectorXd rp = BC.Domain.Cellcenters.X;

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(8 * (Nx + Ntetta + 2));
        VectorXd BCRHS = VectorXd::Zero(nTotal);

        const double cornerVal = cornerScaleRadial2D(BC.Top, rp, dt_end);
        for (int c = 0; c < 4; ++c)
        {
            const Index idx = BC.Domain.Corners[c] - 1;
            addTriplet(triplets, idx, idx, cornerVal);
        }

        assembleTopBottomRadial2D(BC, Nx, Ntetta, rp, dt_1, dt_end, triplets, BCRHS);
        assembleLeftRight2D(BC, Nx, Ntetta, dx_1, dx_end, triplets, BCRHS);

        return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
    }

    std::tuple<SpMat, VectorXd> boundaryCondition3D(const BoundaryCondition &BC)
    {
        const internal::GridGeometry g(BC.Domain);
        internal::checkBoundarySizes(g, BC);
        const int nTotal = static_cast<int>(g.paddedSize());

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(8 * (g.n[0] * g.n[1] + g.n[1] * g.n[2] + g.n[0] * g.n[2]) +
                         BC.Domain.Corners.size() + BC.Domain.Edges.size());
        VectorXd BCRHS = VectorXd::Zero(nTotal);

        // Corner and edge ghosts are not used by any stencil: pin them to zero.
        for (Index c = 0; c < BC.Domain.Corners.size(); ++c)
        {
            addTriplet(triplets, BC.Domain.Corners[c] - 1, BC.Domain.Corners[c] - 1, 1.0);
        }
        for (Index e = 0; e < BC.Domain.Edges.size(); ++e)
        {
            addTriplet(triplets, BC.Domain.Edges[e] - 1, BC.Domain.Edges[e] - 1, 1.0);
        }

        const sBC *low[3] = {&BC.Left, &BC.Bottom, &BC.Back};
        const sBC *high[3] = {&BC.Right, &BC.Top, &BC.Front};

        internal::withGeometry(BC.Domain, [&](const auto &g)
                               { g.forEachAxis([&](auto axis)
                                               {
            const sBC &lo = *low[axis];
            const sBC &hi = *high[axis];
            const bool periodic = lo.Periodic || hi.Periodic;
            const Index step = g.stride[axis];
            const double wLo = g.width(axis)[0];
            const double wHi = g.width(axis)[g.n[axis] + 1];

            g.forEachCell([&](int i, int j, int k)
                          {
            if (g.along(axis, i, j, k) != 0) {
                return;
            }
            // Row and column of this face in the A, B, C arrays.
            const int   row     = axis == 0 ? j : i;
            const int   col     = axis == 2 ? j : k;
            const Index first   = g.cell(i, j, k);
            const Index last    = first + (g.n[axis] - 1) * step;
            const Index ghostLo = first - step;
            const Index ghostHi = last + step;

            if (periodic) {
                // Equal gradients and equal face values on both sides.
                addTriplet(triplets, ghostHi, ghostHi, 1.0);
                addTriplet(triplets, ghostHi, last, -1.0);
                addTriplet(triplets, ghostHi, ghostLo, wHi / wLo);
                addTriplet(triplets, ghostHi, first, -wHi / wLo);
                addTriplet(triplets, ghostLo, ghostLo, 1.0);
                addTriplet(triplets, ghostLo, first, 1.0);
                addTriplet(triplets, ghostLo, last, -1.0);
                addTriplet(triplets, ghostLo, ghostHi, -1.0);
                return;
            }

            const double scale   = g.scale(axis, i, j);
            const double slopeHi = hi.A(row, col) / (wHi * scale);
            const double slopeLo = lo.A(row, col) / (wLo * scale);
            addTriplet(triplets, ghostHi, ghostHi, hi.B(row, col) / 2.0 + slopeHi);
            addTriplet(triplets, ghostHi, last, hi.B(row, col) / 2.0 - slopeHi);
            BCRHS[ghostHi] = hi.C(row, col);
            addTriplet(triplets, ghostLo, first, -(lo.B(row, col) / 2.0 + slopeLo));
            addTriplet(triplets, ghostLo, ghostLo, -(lo.B(row, col) / 2.0 - slopeLo));
            BCRHS[ghostLo] = -lo.C(row, col); }); }); });

        return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
    }

    std::tuple<SpMat, VectorXd> boundaryConditionCylindrical3D(const BoundaryCondition &BC)
    {
        return boundaryCondition3D(BC);
    }

} // namespace CFVTool
