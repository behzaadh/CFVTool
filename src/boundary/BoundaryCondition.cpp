/**
 * @file BoundaryCondition.cpp
 * @brief Assembly of \(\mathbf{M}_{bc}\) and \(\mathbf{b}_{bc}\) from Robin BC data.
 *
 * @details
 * For each boundary ghost cell, adds stencil rows enforcing
 * \(A\,\partial\phi/\partial n + B\,\phi = C\). Corner cells in 2D/3D receive
 * combined coefficients. Uses `lin2D` / `lin3D` and @ref sparse_assembly.
 *
 * Theory: @ref boundary_conditions.
 */

#include "cfvtool.h"
#include "internal/SparseAssembly.hpp"
#include "internal/GridIndex.hpp"

#include <algorithm>
#include <vector>

namespace CFVTool {
namespace {

using Eigen::Index;
using internal::addTriplet;
using internal::fromTriplets;
using internal::lin2D;
using internal::lin3D;

double cornerScale2D(const sBC& top, double dy_end)
{
    double maxVal = 0.0;
    for (Eigen::Index k = 0; k < top.B.rows(); ++k) {
        maxVal = std::max(maxVal, top.B(k, 0) / 2.0 + top.A(k, 0) / dy_end);
    }
    return maxVal;
}

double cornerScaleRadial2D(const sBC& top, const VectorXd& rp, double dtetta_end)
{
    double maxVal = 0.0;
    for (Eigen::Index k = 0; k < top.B.rows(); ++k) {
        maxVal = std::max(maxVal, top.B(k, 0) / 2.0 + top.A(k, 0) / (dtetta_end * rp[k]));
    }
    return maxVal;
}

void assembleTopBottom2D(const BoundaryCondition& BC, unsigned int Nx, unsigned int Ny,
                         double dy_1, double dy_end,
                         std::vector<Eigen::Triplet<double>>& triplets, VectorXd& BCRHS)
{
    if (!BC.Top.Periodic && !BC.Bottom.Periodic) {
        const Index jTop = static_cast<Index>(Ny + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jTop, Nx);
            addTriplet(triplets, idx, idx,
                       BC.Top.B(i - 1, 0) / 2.0 + BC.Top.A(i - 1, 0) / dy_end);
            addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx),
                       BC.Top.B(i - 1, 0) / 2.0 - BC.Top.A(i - 1, 0) / dy_end);
            BCRHS[idx] = BC.Top.C(i - 1, 0);
        }
        const Index jBot = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jBot, Nx);
            addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx),
                       -(BC.Bottom.B(i - 1, 0) / 2.0 + BC.Bottom.A(i - 1, 0) / dy_1));
            addTriplet(triplets, idx, idx,
                       -(BC.Bottom.B(i - 1, 0) / 2.0 - BC.Bottom.A(i - 1, 0) / dy_1));
            BCRHS[idx] = -BC.Bottom.C(i - 1, 0);
        }
    } else {
        const Index jTop = static_cast<Index>(Ny + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jTop, Nx);
            addTriplet(triplets, idx, idx, 1.0);
            addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx), -1.0);
            addTriplet(triplets, idx, lin2D(i, 0, Nx), dy_end / dy_1);
            addTriplet(triplets, idx, lin2D(i, 1, Nx), -dy_end / dy_1);
            BCRHS[idx] = 0.0;
        }
        const Index jBot = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jBot, Nx);
            addTriplet(triplets, idx, idx, 1.0);
            addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx), 1.0);
            addTriplet(triplets, idx, lin2D(i, Ny, Nx), -1.0);
            addTriplet(triplets, idx, lin2D(i, Ny + 1, Nx), -1.0);
            BCRHS[idx] = 0.0;
        }
    }
}

void assembleLeftRight2D(const BoundaryCondition& BC, unsigned int Nx, unsigned int Ny,
                           double dx_1, double dx_end,
                           std::vector<Eigen::Triplet<double>>& triplets, VectorXd& BCRHS)
{
    if (!BC.Right.Periodic && !BC.Left.Periodic) {
        const Index iRight = static_cast<Index>(Nx + 1);
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            const Index idx = lin2D(iRight, j, Nx);
            addTriplet(triplets, idx, idx,
                       BC.Right.B(j - 1, 0) / 2.0 + BC.Right.A(j - 1, 0) / dx_end);
            addTriplet(triplets, idx, lin2D(iRight - 1, j, Nx),
                       BC.Right.B(j - 1, 0) / 2.0 - BC.Right.A(j - 1, 0) / dx_end);
            BCRHS[idx] = BC.Right.C(j - 1, 0);
        }
        const Index iLeft = 0;
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            const Index idx = lin2D(iLeft, j, Nx);
            addTriplet(triplets, idx, lin2D(iLeft + 1, j, Nx),
                       -(BC.Left.B(j - 1, 0) / 2.0 + BC.Left.A(j - 1, 0) / dx_1));
            addTriplet(triplets, idx, idx,
                       -(BC.Left.B(j - 1, 0) / 2.0 - BC.Left.A(j - 1, 0) / dx_1));
            BCRHS[idx] = -BC.Left.C(j - 1, 0);
        }
    } else {
        const Index iRight = static_cast<Index>(Nx + 1);
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            const Index idx = lin2D(iRight, j, Nx);
            addTriplet(triplets, idx, idx, 1.0);
            addTriplet(triplets, idx, lin2D(iRight - 1, j, Nx), -1.0);
            addTriplet(triplets, idx, lin2D(0, j, Nx), dx_end / dx_1);
            addTriplet(triplets, idx, lin2D(1, j, Nx), -dx_end / dx_1);
            BCRHS[idx] = 0.0;
        }
        const Index iLeft = 0;
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            const Index idx = lin2D(iLeft, j, Nx);
            addTriplet(triplets, idx, idx, 1.0);
            addTriplet(triplets, idx, lin2D(iLeft + 1, j, Nx), 1.0);
            addTriplet(triplets, idx, lin2D(Nx, j, Nx), -1.0);
            addTriplet(triplets, idx, lin2D(Nx + 1, j, Nx), -1.0);
            BCRHS[idx] = 0.0;
        }
    }
}

void assembleTopBottomRadial2D(const BoundaryCondition& BC, unsigned int Nx, unsigned int Ntetta,
                               const VectorXd& rp, double dtetta_1, double dtetta_end,
                               std::vector<Eigen::Triplet<double>>& triplets, VectorXd& BCRHS)
{
    if (!BC.Top.Periodic && !BC.Bottom.Periodic) {
        const Index jTop = static_cast<Index>(Ntetta + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jTop, Nx);
            const double denom = dtetta_end * rp(i - 1);
            addTriplet(triplets, idx, idx,
                       BC.Top.B(i - 1, 0) / 2.0 + BC.Top.A(i - 1, 0) / denom);
            addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx),
                       BC.Top.B(i - 1, 0) / 2.0 - BC.Top.A(i - 1, 0) / denom);
            BCRHS[idx] = BC.Top.C(i - 1, 0);
        }
        const Index jBot = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jBot, Nx);
            const double denom = dtetta_1 * rp(i - 1);
            addTriplet(triplets, idx, lin2D(i, jBot + 1, Nx),
                       -(BC.Bottom.B(i - 1, 0) / 2.0 + BC.Bottom.A(i - 1, 0) / denom));
            addTriplet(triplets, idx, idx,
                       -(BC.Bottom.B(i - 1, 0) / 2.0 - BC.Bottom.A(i - 1, 0) / denom));
            BCRHS[idx] = -BC.Bottom.C(i - 1, 0);
        }
    } else {
        const Index jTop = static_cast<Index>(Ntetta + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            const Index idx = lin2D(i, jTop, Nx);
            addTriplet(triplets, idx, idx, 1.0);
            addTriplet(triplets, idx, lin2D(i, jTop - 1, Nx), -1.0);
            addTriplet(triplets, idx, lin2D(i, 0, Nx), dtetta_end / dtetta_1);
            addTriplet(triplets, idx, lin2D(i, 1, Nx), -dtetta_end / dtetta_1);
            BCRHS[idx] = 0.0;
        }
        const Index jBot = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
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

sBC::sBC(MatrixXd& a, MatrixXd& b, MatrixXd& c, bool& periodic)
{
    A        = a;
    B        = b;
    C        = c;
    Periodic = periodic;
}

BoundaryCondition::BoundaryCondition(MeshStructure& domain,
                                     sBC&           left,
                                     sBC&           right,
                                     sBC&           bottom,
                                     sBC&           top,
                                     sBC&           back,
                                     sBC&           front)
{
    Domain = domain;
    Left   = left;
    Right  = right;
    Bottom = bottom;
    Top    = top;
    Back   = back;
    Front  = front;
}

BoundaryCondition createBC(const MeshStructure& m)
{
    const double d = m.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return createBC1D(m);
    }
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D) || dimIs(d, eRadial_2D)) {
        return createBC2D(m);
    }
    if (dimIs(d, eCartesian_3D) || dimIs(d, eCylindrical_3D) || dimIs(d, eSpherical_3D)) {
        return createBC3D(m);
    }
    return BoundaryCondition();
}

BoundaryCondition createBC1D(const MeshStructure& m)
{
    BoundaryCondition BC;
    BC.Domain = m;
    BC.Right.A.resize(1, 1); BC.Right.A << 1;
    BC.Right.B.resize(1, 1); BC.Right.B << 0;
    BC.Right.C.resize(1, 1); BC.Right.C << 0;
    BC.Right.Periodic = false;
    BC.Left.A.resize(1, 1); BC.Left.A << 1;
    BC.Left.B.resize(1, 1); BC.Left.B << 0;
    BC.Left.C.resize(1, 1); BC.Left.C << 0;
    BC.Left.Periodic = false;
    return BC;
}

BoundaryCondition createBC2D(const MeshStructure& m)
{
    BoundaryCondition BC;
    const auto Nx = m.Dims[0];
    const auto Ny = m.Dims[1];
    BC.Domain     = m;
    BC.Top.A        = MatrixXd::Ones(Nx, 1);
    BC.Top.B        = MatrixXd::Zero(Nx, 1);
    BC.Top.C        = MatrixXd::Zero(Nx, 1);
    BC.Top.Periodic = false;
    BC.Bottom.A        = MatrixXd::Ones(Nx, 1);
    BC.Bottom.B        = MatrixXd::Zero(Nx, 1);
    BC.Bottom.C        = MatrixXd::Zero(Nx, 1);
    BC.Bottom.Periodic = false;
    BC.Right.A        = MatrixXd::Ones(Ny, 1);
    BC.Right.B        = MatrixXd::Zero(Ny, 1);
    BC.Right.C        = MatrixXd::Zero(Ny, 1);
    BC.Right.Periodic = false;
    BC.Left.A        = MatrixXd::Ones(Ny, 1);
    BC.Left.B        = MatrixXd::Zero(Ny, 1);
    BC.Left.C        = MatrixXd::Zero(Ny, 1);
    BC.Left.Periodic = false;
    return BC;
}

BoundaryCondition createBC3D(const MeshStructure& m)
{
    BoundaryCondition BC;
    const auto Nx = m.Dims[0];
    const auto Ny = m.Dims[1];
    const auto Nz = m.Dims[2];
    BC.Domain     = m;
    BC.Top.A        = MatrixXd::Ones(Nx, Nz);
    BC.Top.B        = MatrixXd::Zero(Nx, Nz);
    BC.Top.C        = MatrixXd::Zero(Nx, Nz);
    BC.Top.Periodic = false;
    BC.Bottom.A        = MatrixXd::Ones(Nx, Nz);
    BC.Bottom.B        = MatrixXd::Zero(Nx, Nz);
    BC.Bottom.C        = MatrixXd::Zero(Nx, Nz);
    BC.Bottom.Periodic = false;
    BC.Right.A        = MatrixXd::Ones(Ny, Nz);
    BC.Right.B        = MatrixXd::Zero(Ny, Nz);
    BC.Right.C        = MatrixXd::Zero(Ny, Nz);
    BC.Right.Periodic = false;
    BC.Left.A        = MatrixXd::Ones(Ny, Nz);
    BC.Left.B        = MatrixXd::Zero(Ny, Nz);
    BC.Left.C        = MatrixXd::Zero(Ny, Nz);
    BC.Left.Periodic = false;
    BC.Front.A        = MatrixXd::Ones(Nx, Ny);
    BC.Front.B        = MatrixXd::Zero(Nx, Ny);
    BC.Front.C        = MatrixXd::Zero(Nx, Ny);
    BC.Front.Periodic = false;
    BC.Back.A        = MatrixXd::Ones(Nx, Ny);
    BC.Back.B        = MatrixXd::Zero(Nx, Ny);
    BC.Back.C        = MatrixXd::Zero(Nx, Ny);
    BC.Back.Periodic = false;
    return BC;
}

std::tuple<SpMat, VectorXd> boundaryCondition(const BoundaryCondition& BC)
{
    const double d = BC.Domain.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return boundaryCondition1D(BC);
    }
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D)) {
        return boundaryCondition2D(BC);
    }
    if (dimIs(d, eRadial_2D)) {
        return boundaryConditionRadial2D(BC);
    }
    if (dimIs(d, eCartesian_3D)) {
        return boundaryCondition3D(BC);
    }
    if (dimIs(d, eCylindrical_3D)) {
        return boundaryConditionCylindrical3D(BC);
    }
    return std::make_tuple(SpMat(), VectorXd());
}

std::tuple<SpMat, VectorXd> boundaryCondition1D(const BoundaryCondition& BC)
{
    if ((BC.Left.A.size() < 1) || (BC.Left.B.size() < 1) || (BC.Left.C.size() < 1) ||
        (BC.Right.A.size() < 1) || (BC.Right.B.size() < 1) || (BC.Right.C.size() < 1)) {
        return std::make_tuple(SpMat(), VectorXd());
    }

    const auto   Nx     = BC.Domain.Dims[0];
    const double dx_1   = BC.Domain.Cellsize.X[0];
    const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
    const int    n      = Nx + 2;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(8);
    VectorXd BCRHS = VectorXd::Zero(n);

    if (!BC.Right.Periodic || !BC.Left.Periodic) {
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
    } else {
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

std::tuple<SpMat, VectorXd> boundaryCondition2D(const BoundaryCondition& BC)
{
    const unsigned int Nx     = BC.Domain.Dims[0];
    const unsigned int Ny     = BC.Domain.Dims[1];
    const int          nTotal = static_cast<int>((Nx + 2) * (Ny + 2));
    const double       dx_1   = BC.Domain.Cellsize.X[0];
    const double       dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
    const double       dy_1   = BC.Domain.Cellsize.Y[0];
    const double       dy_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(8 * (Nx + Ny + 2));
    VectorXd BCRHS = VectorXd::Zero(nTotal);

    const double cornerVal = cornerScale2D(BC.Top, dy_end);
    for (int c = 0; c < 4; ++c) {
        const Index idx = BC.Domain.Corners[c] - 1;
        addTriplet(triplets, idx, idx, cornerVal);
    }

    assembleTopBottom2D(BC, Nx, Ny, dy_1, dy_end, triplets, BCRHS);
    assembleLeftRight2D(BC, Nx, Ny, dx_1, dx_end, triplets, BCRHS);

    return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
}

std::tuple<SpMat, VectorXd> boundaryConditionRadial2D(const BoundaryCondition& BC)
{
    const unsigned int Nx     = BC.Domain.Dims[0];
    const unsigned int Ntetta = BC.Domain.Dims[1];
    const int          nTotal = static_cast<int>((Nx + 2) * (Ntetta + 2));
    const double       dx_1   = BC.Domain.Cellsize.X[0];
    const double       dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
    const double       dt_1   = BC.Domain.Cellsize.Y[0];
    const double       dt_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];
    const VectorXd     rp     = BC.Domain.Cellcenters.X;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(8 * (Nx + Ntetta + 2));
    VectorXd BCRHS = VectorXd::Zero(nTotal);

    const double cornerVal = cornerScaleRadial2D(BC.Top, rp, dt_end);
    for (int c = 0; c < 4; ++c) {
        const Index idx = BC.Domain.Corners[c] - 1;
        addTriplet(triplets, idx, idx, cornerVal);
    }

    assembleTopBottomRadial2D(BC, Nx, Ntetta, rp, dt_1, dt_end, triplets, BCRHS);
    assembleLeftRight2D(BC, Nx, Ntetta, dx_1, dx_end, triplets, BCRHS);

    return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
}

std::tuple<SpMat, VectorXd> boundaryCondition3D(const BoundaryCondition& BC)
{
    const unsigned int Nx = BC.Domain.Dims[0];
    const unsigned int Ny = BC.Domain.Dims[1];
    const unsigned int Nz = BC.Domain.Dims[2];
    const int nTotal = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));

    const double dx_1   = BC.Domain.Cellsize.X[0];
    const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
    const double dy_1   = BC.Domain.Cellsize.Y[0];
    const double dy_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];
    const double dz_1   = BC.Domain.Cellsize.Z[0];
    const double dz_end = BC.Domain.Cellsize.Z[BC.Domain.Cellsize.Z.size() - 1];

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(8 * ((Nx + 1) * (Ny + 1) + (Nx + 1) * (Nz + 1) + (Ny + 1) * (Nz + 1)));
    VectorXd BCRHS = VectorXd::Zero(nTotal);

    for (int c = 0; c < BC.Domain.Corners.size(); ++c) {
        const Index idx = BC.Domain.Corners[c] - 1;
        addTriplet(triplets, idx, idx, 1.0);
    }
    for (int e = 0; e < BC.Domain.Edges.size(); ++e) {
        const Index idx = BC.Domain.Edges[e] - 1;
        addTriplet(triplets, idx, idx, 1.0);
    }

    auto faceTopBottom = [&](bool periodic) {
        if (!periodic) {
            const Index jTop = static_cast<Index>(Ny + 1);
            for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
                for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                    const Index idx = lin3D(i, jTop, k, Nx, Ny);
                    const Index bcI = i - 1;
                    const Index bcK = k - 1;
                    addTriplet(triplets, idx, idx,
                               BC.Top.B(bcI, bcK) / 2.0 + BC.Top.A(bcI, bcK) / dy_end);
                    addTriplet(triplets, idx, lin3D(i, jTop - 1, k, Nx, Ny),
                               BC.Top.B(bcI, bcK) / 2.0 - BC.Top.A(bcI, bcK) / dy_end);
                    BCRHS[idx] = BC.Top.C(bcI, bcK);
                }
            }
            const Index jBot = 0;
            for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
                for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                    const Index idx = lin3D(i, jBot, k, Nx, Ny);
                    const Index bcI = i - 1;
                    const Index bcK = k - 1;
                    addTriplet(triplets, idx, lin3D(i, jBot + 1, k, Nx, Ny),
                               -(BC.Bottom.B(bcI, bcK) / 2.0 + BC.Bottom.A(bcI, bcK) / dy_1));
                    addTriplet(triplets, idx, idx,
                               -(BC.Bottom.B(bcI, bcK) / 2.0 - BC.Bottom.A(bcI, bcK) / dy_1));
                    BCRHS[idx] = -BC.Bottom.C(bcI, bcK);
                }
            }
        } else {
            const Index jTop = static_cast<Index>(Ny + 1);
            for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
                for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                    const Index idx = lin3D(i, jTop, k, Nx, Ny);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin3D(i, jTop - 1, k, Nx, Ny), -1.0);
                    addTriplet(triplets, idx, lin3D(i, 0, k, Nx, Ny), dy_end / dy_1);
                    addTriplet(triplets, idx, lin3D(i, 1, k, Nx, Ny), -dy_end / dy_1);
                    BCRHS[idx] = 0.0;
                }
            }
            const Index jBot = 0;
            for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
                for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                    const Index idx = lin3D(i, jBot, k, Nx, Ny);
                    addTriplet(triplets, idx, idx, 1.0);
                    addTriplet(triplets, idx, lin3D(i, jBot + 1, k, Nx, Ny), 1.0);
                    addTriplet(triplets, idx, lin3D(i, Ny, k, Nx, Ny), -1.0);
                    addTriplet(triplets, idx, lin3D(i, Ny + 1, k, Nx, Ny), -1.0);
                    BCRHS[idx] = 0.0;
                }
            }
        }
    };

    faceTopBottom(BC.Top.Periodic || BC.Bottom.Periodic);

    if (!BC.Right.Periodic && !BC.Left.Periodic) {
        const Index iRight = static_cast<Index>(Nx + 1);
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(iRight, j, k, Nx, Ny);
                addTriplet(triplets, idx, idx,
                           BC.Right.B(j - 1, k - 1) / 2.0 + BC.Right.A(j - 1, k - 1) / dx_end);
                addTriplet(triplets, idx, lin3D(iRight - 1, j, k, Nx, Ny),
                           BC.Right.B(j - 1, k - 1) / 2.0 - BC.Right.A(j - 1, k - 1) / dx_end);
                BCRHS[idx] = BC.Right.C(j - 1, k - 1);
            }
        }
        const Index iLeft = 0;
        for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(iLeft, j, k, Nx, Ny);
                addTriplet(triplets, idx, lin3D(iLeft + 1, j, k, Nx, Ny),
                           -(BC.Left.B(j - 1, k - 1) / 2.0 + BC.Left.A(j - 1, k - 1) / dx_1));
                addTriplet(triplets, idx, idx,
                           -(BC.Left.B(j - 1, k - 1) / 2.0 - BC.Left.A(j - 1, k - 1) / dx_1));
                BCRHS[idx] = -BC.Left.C(j - 1, k - 1);
            }
        }
    }

    if (!BC.Front.Periodic && !BC.Back.Periodic) {
        const Index kFront = static_cast<Index>(Nz + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
                const Index idx = lin3D(i, j, kFront, Nx, Ny);
                addTriplet(triplets, idx, idx,
                           BC.Front.B(i - 1, j - 1) / 2.0 + BC.Front.A(i - 1, j - 1) / dz_end);
                addTriplet(triplets, idx, lin3D(i, j, kFront - 1, Nx, Ny),
                           BC.Front.B(i - 1, j - 1) / 2.0 - BC.Front.A(i - 1, j - 1) / dz_end);
                BCRHS[idx] = BC.Front.C(i - 1, j - 1);
            }
        }
        const Index kBack = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index j = 1; j <= static_cast<Index>(Ny); ++j) {
                const Index idx = lin3D(i, j, kBack, Nx, Ny);
                addTriplet(triplets, idx, lin3D(i, j, kBack + 1, Nx, Ny),
                           -(BC.Back.B(i - 1, j - 1) / 2.0 + BC.Back.A(i - 1, j - 1) / dz_1));
                addTriplet(triplets, idx, idx,
                           -(BC.Back.B(i - 1, j - 1) / 2.0 - BC.Back.A(i - 1, j - 1) / dz_1));
                BCRHS[idx] = -BC.Back.C(i - 1, j - 1);
            }
        }
    }

    return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
}

std::tuple<SpMat, VectorXd> boundaryConditionCylindrical3D(const BoundaryCondition& BC)
{
    const unsigned int Nx     = BC.Domain.Dims[0];
    const unsigned int Ntetta = BC.Domain.Dims[1];
    const unsigned int Nz     = BC.Domain.Dims[2];
    const int          nTotal = static_cast<int>((Nx + 2) * (Ntetta + 2) * (Nz + 2));

    const double   dx_1   = BC.Domain.Cellsize.X[0];
    const double   dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];
    const double   dt_1   = BC.Domain.Cellsize.Y[0];
    const double   dt_end = BC.Domain.Cellsize.Y[BC.Domain.Cellsize.Y.size() - 1];
    const double   dz_1   = BC.Domain.Cellsize.Z[0];
    const double   dz_end = BC.Domain.Cellsize.Z[BC.Domain.Cellsize.Z.size() - 1];
    const VectorXd rp     = BC.Domain.Cellcenters.X;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(8 * ((Nx + 1) * (Ntetta + 1) + (Nx + 1) * (Nz + 1) + (Ntetta + 1) * (Nz + 1)));
    VectorXd BCRHS = VectorXd::Zero(nTotal);

    for (int c = 0; c < BC.Domain.Corners.size(); ++c) {
        addTriplet(triplets, BC.Domain.Corners[c] - 1, BC.Domain.Corners[c] - 1, 1.0);
    }
    for (int e = 0; e < BC.Domain.Edges.size(); ++e) {
        addTriplet(triplets, BC.Domain.Edges[e] - 1, BC.Domain.Edges[e] - 1, 1.0);
    }

    if (!BC.Top.Periodic && !BC.Bottom.Periodic) {
        const Index jTop = static_cast<Index>(Ntetta + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(i, jTop, k, Nx, Ntetta);
                const double denom = dt_end * rp(i - 1);
                addTriplet(triplets, idx, idx,
                           BC.Top.B(i - 1, k - 1) / 2.0 + BC.Top.A(i - 1, k - 1) / denom);
                addTriplet(triplets, idx, lin3D(i, jTop - 1, k, Nx, Ntetta),
                           BC.Top.B(i - 1, k - 1) / 2.0 - BC.Top.A(i - 1, k - 1) / denom);
                BCRHS[idx] = BC.Top.C(i - 1, k - 1);
            }
        }
        const Index jBot = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(i, jBot, k, Nx, Ntetta);
                const double denom = dt_1 * rp(i - 1);
                addTriplet(triplets, idx, lin3D(i, jBot + 1, k, Nx, Ntetta),
                           -(BC.Bottom.B(i - 1, k - 1) / 2.0 + BC.Bottom.A(i - 1, k - 1) / denom));
                addTriplet(triplets, idx, idx,
                           -(BC.Bottom.B(i - 1, k - 1) / 2.0 - BC.Bottom.A(i - 1, k - 1) / denom));
                BCRHS[idx] = -BC.Bottom.C(i - 1, k - 1);
            }
        }
    }

    if (!BC.Right.Periodic && !BC.Left.Periodic) {
        const Index iRight = static_cast<Index>(Nx + 1);
        for (Index j = 1; j <= static_cast<Index>(Ntetta); ++j) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(iRight, j, k, Nx, Ntetta);
                addTriplet(triplets, idx, idx,
                           BC.Right.B(j - 1, k - 1) / 2.0 + BC.Right.A(j - 1, k - 1) / dx_end);
                addTriplet(triplets, idx, lin3D(iRight - 1, j, k, Nx, Ntetta),
                           BC.Right.B(j - 1, k - 1) / 2.0 - BC.Right.A(j - 1, k - 1) / dx_end);
                BCRHS[idx] = BC.Right.C(j - 1, k - 1);
            }
        }
        const Index iLeft = 0;
        for (Index j = 1; j <= static_cast<Index>(Ntetta); ++j) {
            for (Index k = 1; k <= static_cast<Index>(Nz); ++k) {
                const Index idx = lin3D(iLeft, j, k, Nx, Ntetta);
                addTriplet(triplets, idx, lin3D(iLeft + 1, j, k, Nx, Ntetta),
                           -(BC.Left.B(j - 1, k - 1) / 2.0 + BC.Left.A(j - 1, k - 1) / dx_1));
                addTriplet(triplets, idx, idx,
                           -(BC.Left.B(j - 1, k - 1) / 2.0 - BC.Left.A(j - 1, k - 1) / dx_1));
                BCRHS[idx] = -BC.Left.C(j - 1, k - 1);
            }
        }
    }

    if (!BC.Front.Periodic && !BC.Back.Periodic) {
        const Index kFront = static_cast<Index>(Nz + 1);
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index j = 1; j <= static_cast<Index>(Ntetta); ++j) {
                const Index idx = lin3D(i, j, kFront, Nx, Ntetta);
                addTriplet(triplets, idx, idx,
                           BC.Front.B(i - 1, j - 1) / 2.0 + BC.Front.A(i - 1, j - 1) / dz_end);
                addTriplet(triplets, idx, lin3D(i, j, kFront - 1, Nx, Ntetta),
                           BC.Front.B(i - 1, j - 1) / 2.0 - BC.Front.A(i - 1, j - 1) / dz_end);
                BCRHS[idx] = BC.Front.C(i - 1, j - 1);
            }
        }
        const Index kBack = 0;
        for (Index i = 1; i <= static_cast<Index>(Nx); ++i) {
            for (Index j = 1; j <= static_cast<Index>(Ntetta); ++j) {
                const Index idx = lin3D(i, j, kBack, Nx, Ntetta);
                addTriplet(triplets, idx, lin3D(i, j, kBack + 1, Nx, Ntetta),
                           -(BC.Back.B(i - 1, j - 1) / 2.0 + BC.Back.A(i - 1, j - 1) / dz_1));
                addTriplet(triplets, idx, idx,
                           -(BC.Back.B(i - 1, j - 1) / 2.0 - BC.Back.A(i - 1, j - 1) / dz_1));
                BCRHS[idx] = -BC.Back.C(i - 1, j - 1);
            }
        }
    }

    return std::make_tuple(fromTriplets(nTotal, nTotal, triplets), BCRHS);
}

} // namespace CFVTool
