/**
 * @file Discretization.cpp
 * @brief Finite-volume stencils for diffusion, convection, transient, and source terms.
 *
 * @details
 * Each `*Term` function loops interior cells, computes face flux coefficients,
 * and pushes triplets. Formulas match the MATLAB FVTool reference implementations
 * in `matlab/Discretization/`.
 *
 * Chapter: @ref discretization_operators.
 */

#include "discretization/Discretization.hpp"
#include "fields/FieldVariables.hpp"
#include "CFVTool_global.h"
#include "internal/GridIndex.hpp"
#include "internal/SparseAssembly.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace CFVTool {
namespace {

using Eigen::Index;
using internal::addTriplet;
using internal::fromTriplets;
using internal::lin2D;
using internal::lin3D;

double fsign(double v)
{
    const double eps = std::numeric_limits<double>::epsilon();
    if (std::fabs(v) >= eps) {
        return v;
    }
    if (v == 0.0) {
        return eps;
    }
    return eps * (v < 0 ? -1.0 : 1.0);
}

} // namespace

SpMat diffusionTerm1D(const FaceVariable& D)
{
    const auto   Nx = D.Domain.Dims[0];
    const int    n  = Nx + 2;
    const VectorXd& DX = D.Domain.Cellsize.X;
    VectorXd dx(Nx + 1);
    for (int i = 0; i < Nx + 1; ++i) {
        dx(i) = 0.5 * (DX(i) + DX(i + 1));
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(3 * Nx);

    for (int i = 0; i < Nx; ++i) {
        const int row = i + 1;
        const double De = D.Xvalue(i + 1, 0) / (dx(i + 1) * DX(i + 1));
        const double Dw = D.Xvalue(i, 0) / (dx(i) * DX(i + 1));
        addTriplet(triplets, row, row - 1, Dw);
        addTriplet(triplets, row, row, -(De + Dw));
        addTriplet(triplets, row, row + 1, De);
    }

    return fromTriplets(n, n, triplets);
}

SpMat diffusionTermCylindrical1D(const FaceVariable& D)
{
    const auto Nx = D.Domain.Dims[0];
    const int  n  = Nx + 2;
    const VectorXd& DX = D.Domain.Cellsize.X;
    const VectorXd& rp = D.Domain.Cellcenters.X;
    const VectorXd& rf = D.Domain.Facecenters.X;
    VectorXd dx(Nx + 1);
    for (int i = 0; i < Nx + 1; ++i) {
        dx(i) = 0.5 * (DX(i) + DX(i + 1));
    }

    std::vector<Eigen::Triplet<double>> triplets;
    for (int i = 0; i < Nx; ++i) {
        const int row = i + 1;
        const double De = rf(i + 1) * D.Xvalue(i + 1, 0) / (rp(i) * dx(i + 1) * DX(i + 1));
        const double Dw = rf(i) * D.Xvalue(i, 0) / (rp(i) * dx(i) * DX(i + 1));
        addTriplet(triplets, row, row - 1, Dw);
        addTriplet(triplets, row, row, -(De + Dw));
        addTriplet(triplets, row, row + 1, De);
    }
    return fromTriplets(n, n, triplets);
}

SpMat diffusionTermSpherical1D(const FaceVariable& D)
{
    const auto Nx = D.Domain.Dims[0];
    const int  n  = Nx + 2;
    const VectorXd& DX = D.Domain.Cellsize.X;
    const VectorXd& rf = D.Domain.Facecenters.X;
    VectorXd dx(Nx + 1);
    for (int i = 0; i < Nx + 1; ++i) {
        dx(i) = 0.5 * (DX(i) + DX(i + 1));
    }

    std::vector<Eigen::Triplet<double>> triplets;
    for (int i = 0; i < Nx; ++i) {
        const int    row  = i + 1;
        const double vol  = (rf(i + 1) * rf(i + 1) * rf(i + 1) - rf(i) * rf(i) * rf(i)) / 3.0;
        const double De   = D.Xvalue(i + 1, 0) * rf(i + 1) * rf(i + 1) / (vol * dx(i + 1));
        const double Dw   = D.Xvalue(i, 0) * rf(i) * rf(i) / (vol * dx(i));
        addTriplet(triplets, row, row - 1, Dw);
        addTriplet(triplets, row, row, -(De + Dw));
        addTriplet(triplets, row, row + 1, De);
    }
    return fromTriplets(n, n, triplets);
}

SpMat diffusionTerm2D(const FaceVariable& D)
{
    const unsigned int Nx = D.Domain.Dims[0];
    const unsigned int Ny = D.Domain.Dims[1];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2));

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(5 * Nx * Ny);

    for (unsigned int j = 0; j < Ny; ++j) {
        for (unsigned int i = 0; i < Nx; ++i) {
            const Index row = lin2D(i + 1, j + 1, Nx);
            const double dx_i   = D.Domain.Cellsize.X[i + 1];
            const double dx_ip1 = D.Domain.Cellsize.X[i + 2];
            const double dy_j   = D.Domain.Cellsize.Y[j + 1];
            const double dy_jp1 = D.Domain.Cellsize.Y[j + 2];
            const double dx_avg = 0.5 * (dx_i + dx_ip1);
            const double dy_avg = 0.5 * (dy_j + dy_jp1);

            const double De = D.Xvalue(i + 1, j) / (dx_avg * dx_ip1);
            const double Dw = D.Xvalue(i, j) / (dx_avg * dx_ip1);
            const double Dn = D.Yvalue(i, j + 1) / (dy_avg * dy_jp1);
            const double Ds = D.Yvalue(i, j) / (dy_avg * dy_jp1);

            addTriplet(triplets, row, lin2D(i, j + 1, Nx), Dw);
            addTriplet(triplets, row, lin2D(i + 2, j + 1, Nx), De);
            addTriplet(triplets, row, lin2D(i + 1, j, Nx), Ds);
            addTriplet(triplets, row, lin2D(i + 1, j + 2, Nx), Dn);
            addTriplet(triplets, row, row, -(De + Dw + Dn + Ds));
        }
    }

    return fromTriplets(n, n, triplets);
}

SpMat diffusionTerm3D(const FaceVariable& D)
{
    const unsigned int Nx = D.Domain.Dims[0];
    const unsigned int Ny = D.Domain.Dims[1];
    const unsigned int Nz = D.Domain.Dims[2];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(7 * Nx * Ny * Nz);

    for (unsigned int k = 0; k < Nz; ++k) {
        for (unsigned int j = 0; j < Ny; ++j) {
            for (unsigned int i = 0; i < Nx; ++i) {
                const Index row = lin3D(i + 1, j + 1, k + 1, Nx, Ny);

                const double dx_ip1 = D.Domain.Cellsize.X[i + 2];
                const double dy_jp1 = D.Domain.Cellsize.Y[j + 2];
                const double dz_kp1 = D.Domain.Cellsize.Z[k + 2];
                const double dx_avg = 0.5 * (D.Domain.Cellsize.X[i + 1] + dx_ip1);
                const double dy_avg = 0.5 * (D.Domain.Cellsize.Y[j + 1] + dy_jp1);
                const double dz_avg = 0.5 * (D.Domain.Cellsize.Z[k + 1] + dz_kp1);

                const int jk   = static_cast<int>(j + k * Ny);
                const int jky  = static_cast<int>(j + k * (Ny + 1));
                const int jkyN = static_cast<int>((j + 1) + k * (Ny + 1));
                const int jkz  = static_cast<int>(j + k * Ny);
                const int jkzF = static_cast<int>(j + (k + 1) * Ny);

                const double De = D.Xvalue(i + 1, jk) / (dx_avg * dx_ip1);
                const double Dw = D.Xvalue(i, jk) / (dx_avg * dx_ip1);
                const double Dn = D.Yvalue(i, jkyN) / (dy_avg * dy_jp1);
                const double Ds = D.Yvalue(i, jky) / (dy_avg * dy_jp1);
                const double Df = D.Zvalue(i, jkzF) / (dz_avg * dz_kp1);
                const double Db = D.Zvalue(i, jkz) / (dz_avg * dz_kp1);

                addTriplet(triplets, row, lin3D(i, j + 1, k + 1, Nx, Ny), Dw);
                addTriplet(triplets, row, lin3D(i + 2, j + 1, k + 1, Nx, Ny), De);
                addTriplet(triplets, row, lin3D(i + 1, j, k + 1, Nx, Ny), Ds);
                addTriplet(triplets, row, lin3D(i + 1, j + 2, k + 1, Nx, Ny), Dn);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k, Nx, Ny), Db);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k + 2, Nx, Ny), Df);
                addTriplet(triplets, row, row, -(De + Dw + Dn + Ds + Df + Db));
            }
        }
    }

    return fromTriplets(n, n, triplets);
}

SpMat diffusionTerm(const FaceVariable& D)
{
    const double d = D.Domain.Dimension;
    if (dimIs(d, eCartesian_1D)) return diffusionTerm1D(D);
    if (dimIs(d, eCylindrical_1D)) return diffusionTermCylindrical1D(D);
    if (dimIs(d, eSpherical_1D)) return diffusionTermSpherical1D(D);
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D) || dimIs(d, eRadial_2D)) {
        return diffusionTerm2D(D);
    }
    if (dimIs(d, eCartesian_3D) || dimIs(d, eCylindrical_3D)) {
        return diffusionTerm3D(D);
    }
    return SpMat();
}

SpMat convectionTerm1D(const FaceVariable& u)
{
    const auto Nx = u.Domain.Dims[0];
    const int  n  = Nx + 2;
    const VectorXd& DXe = u.Domain.Cellsize.X.segment(2, Nx);
    const VectorXd& DXw = u.Domain.Cellsize.X.segment(0, Nx);
    const VectorXd  DXp = u.Domain.Cellsize.X.segment(1, Nx);

    std::vector<Eigen::Triplet<double>> triplets;
    for (int i = 0; i < Nx; ++i) {
        const int row = i + 1;
        const double ue = u.Xvalue(i + 1, 0) / (DXp(i) + DXe(i));
        const double uw = u.Xvalue(i, 0) / (DXp(i) + DXw(i));
        addTriplet(triplets, row, row - 1, -uw);
        addTriplet(triplets, row, row, (ue * DXe(i) - uw * DXw(i)) / DXp(i));
        addTriplet(triplets, row, row + 1, ue);
    }
    return fromTriplets(n, n, triplets);
}

SpMat convectionTerm2D(const FaceVariable& u)
{
    const unsigned int Nx = u.Domain.Dims[0];
    const unsigned int Ny = u.Domain.Dims[1];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2));

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(6 * Nx * Ny);

    for (unsigned int j = 0; j < Ny; ++j) {
        for (unsigned int i = 0; i < Nx; ++i) {
            const Index row = lin2D(i + 1, j + 1, Nx);

            const double dxe = u.Domain.Cellsize.X[i + 2];
            const double dxw = u.Domain.Cellsize.X[i];
            const double dxp = u.Domain.Cellsize.X[i + 1];
            const double ue  = u.Xvalue(i + 1, j) / (dxp + dxe);
            const double uw  = u.Xvalue(i, j) / (dxp + dxw);

            const double dyn = u.Domain.Cellsize.Y[j + 2];
            const double dys = u.Domain.Cellsize.Y[j];
            const double dyp = u.Domain.Cellsize.Y[j + 1];
            const double vn  = u.Yvalue(i, j + 1) / (dyp + dyn);
            const double vs  = u.Yvalue(i, j) / (dyp + dys);

            addTriplet(triplets, row, lin2D(i, j + 1, Nx), -uw);
            addTriplet(triplets, row, lin2D(i + 2, j + 1, Nx), ue);
            addTriplet(triplets, row, lin2D(i + 1, j, Nx), -vs);
            addTriplet(triplets, row, lin2D(i + 1, j + 2, Nx), vn);
            addTriplet(triplets, row, row,
                       (ue * dxe - uw * dxw) / dxp + (vn * dyn - vs * dys) / dyp);
        }
    }

    return fromTriplets(n, n, triplets);
}

SpMat convectionTerm3D(const FaceVariable& u)
{
    const unsigned int Nx = u.Domain.Dims[0];
    const unsigned int Ny = u.Domain.Dims[1];
    const unsigned int Nz = u.Domain.Dims[2];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));

    const VectorXd& CX = u.Domain.Cellsize.X;
    const VectorXd& CY = u.Domain.Cellsize.Y;
    const VectorXd& CZ = u.Domain.Cellsize.Z;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(7 * Nx * Ny * Nz);

    for (unsigned int k = 0; k < Nz; ++k) {
        for (unsigned int j = 0; j < Ny; ++j) {
            for (unsigned int i = 0; i < Nx; ++i) {
                const Index row = lin3D(i + 1, j + 1, k + 1, Nx, Ny);

                const double dxe = CX[i + 2], dxw = CX[i], dxp = CX[i + 1];
                const double dyn = CY[j + 2], dys = CY[j], dyp = CY[j + 1];
                const double dzf = CZ[k + 2], dzb = CZ[k], dzp = CZ[k + 1];

                const int xcol  = static_cast<int>(j + k * Ny);
                const int ycolN = static_cast<int>((j + 1) + k * (Ny + 1));
                const int ycolS = static_cast<int>(j + k * (Ny + 1));
                const int zcolF = static_cast<int>(j + (k + 1) * Ny);
                const int zcolB = static_cast<int>(j + k * Ny);

                const double ue = u.Xvalue(i + 1, xcol) / (dxp + dxe);
                const double uw = u.Xvalue(i, xcol) / (dxp + dxw);
                const double vn = u.Yvalue(i, ycolN) / (dyp + dyn);
                const double vs = u.Yvalue(i, ycolS) / (dyp + dys);
                const double wf = u.Zvalue(i, zcolF) / (dzp + dzf);
                const double wb = u.Zvalue(i, zcolB) / (dzp + dzb);

                addTriplet(triplets, row, lin3D(i, j + 1, k + 1, Nx, Ny), -uw);
                addTriplet(triplets, row, lin3D(i + 2, j + 1, k + 1, Nx, Ny), ue);
                addTriplet(triplets, row, lin3D(i + 1, j, k + 1, Nx, Ny), -vs);
                addTriplet(triplets, row, lin3D(i + 1, j + 2, k + 1, Nx, Ny), vn);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k, Nx, Ny), -wb);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k + 2, Nx, Ny), wf);
                addTriplet(triplets, row, row,
                           (ue * dxe - uw * dxw) / dxp + (vn * dyn - vs * dys) / dyp +
                               (wf * dzf - wb * dzb) / dzp);
            }
        }
    }

    return fromTriplets(n, n, triplets);
}

SpMat convectionTerm(const FaceVariable& u)
{
    const double d = u.Domain.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return convectionTerm1D(u);
    }
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D) || dimIs(d, eRadial_2D)) {
        return convectionTerm2D(u);
    }
    return convectionTerm3D(u);
}

SpMat convectionUpwindTerm1D(const FaceVariable& u)
{
    const auto Nx = u.Domain.Dims[0];
    const int  n  = Nx + 2;
    const VectorXd DXp = u.Domain.Cellsize.X.segment(1, Nx);

    std::vector<Eigen::Triplet<double>> triplets;
    for (int i = 0; i < Nx; ++i) {
        const int    row    = i + 1;
        const double ue     = u.Xvalue(i + 1, 0);
        const double uw     = u.Xvalue(i, 0);
        const double ue_min = ue > 0 ? 0.0 : ue;
        const double ue_max = ue < 0 ? 0.0 : ue;
        const double uw_min = uw > 0 ? 0.0 : uw;
        const double uw_max = uw < 0 ? 0.0 : uw;

        double AE = ue_min / DXp(i);
        double AW = -uw_max / DXp(i);
        double AP = (ue_max - uw_min) / DXp(i);

        if (i == 0) {
            AP -= uw_max / (2.0 * DXp(i));
            AW /= 2.0;
        }
        if (i == Nx - 1) {
            AE /= 2.0;
            AP += ue_min / (2.0 * DXp(i));
        }

        addTriplet(triplets, row, row - 1, AW);
        addTriplet(triplets, row, row, AP);
        addTriplet(triplets, row, row + 1, AE);
    }
    return fromTriplets(n, n, triplets);
}

SpMat convectionUpwindTerm2D(const FaceVariable& u)
{
    const unsigned int Nx = u.Domain.Dims[0];
    const unsigned int Ny = u.Domain.Dims[1];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2));
    const VectorXd&    CX = u.Domain.Cellsize.X;
    const VectorXd&    CY = u.Domain.Cellsize.Y;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(6 * Nx * Ny);

    for (unsigned int j = 0; j < Ny; ++j) {
        for (unsigned int i = 0; i < Nx; ++i) {
            const Index  row = lin2D(i + 1, j + 1, Nx);
            const double dxp = CX[i + 1];
            const double dyp = CY[j + 1];

            const double ue = u.Xvalue(i + 1, j);
            const double uw = u.Xvalue(i, j);
            const double vn = u.Yvalue(i, j + 1);
            const double vs = u.Yvalue(i, j);

            const double ue_min = std::min(ue, 0.0), ue_max = std::max(ue, 0.0);
            const double uw_min = std::min(uw, 0.0), uw_max = std::max(uw, 0.0);
            const double vn_min = std::min(vn, 0.0), vn_max = std::max(vn, 0.0);
            const double vs_min = std::min(vs, 0.0), vs_max = std::max(vs, 0.0);

            double AE = ue_min / dxp;
            double AW = -uw_max / dxp;
            double AN = vn_min / dyp;
            double AS = -vs_max / dyp;
            double AP = (ue_max - uw_min) / dxp + (vn_max - vs_min) / dyp;

            if (i == 0) {
                AP -= uw_max / (2.0 * dxp);
                AW /= 2.0;
            }
            if (i == Nx - 1) {
                AE /= 2.0;
                AP += ue_min / (2.0 * dxp);
            }
            if (j == 0) {
                AP -= vs_max / (2.0 * dyp);
                AS /= 2.0;
            }
            if (j == Ny - 1) {
                AN /= 2.0;
                AP += vn_min / (2.0 * dyp);
            }

            addTriplet(triplets, row, lin2D(i, j + 1, Nx), AW);
            addTriplet(triplets, row, lin2D(i + 2, j + 1, Nx), AE);
            addTriplet(triplets, row, lin2D(i + 1, j, Nx), AS);
            addTriplet(triplets, row, lin2D(i + 1, j + 2, Nx), AN);
            addTriplet(triplets, row, row, AP);
        }
    }
    return fromTriplets(n, n, triplets);
}

SpMat convectionUpwindTerm3D(const FaceVariable& u)
{
    const unsigned int Nx = u.Domain.Dims[0];
    const unsigned int Ny = u.Domain.Dims[1];
    const unsigned int Nz = u.Domain.Dims[2];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));
    const VectorXd&    CX = u.Domain.Cellsize.X;
    const VectorXd&    CY = u.Domain.Cellsize.Y;
    const VectorXd&    CZ = u.Domain.Cellsize.Z;

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(9 * Nx * Ny * Nz);

    for (unsigned int k = 0; k < Nz; ++k) {
        for (unsigned int j = 0; j < Ny; ++j) {
            for (unsigned int i = 0; i < Nx; ++i) {
                const Index  row = lin3D(i + 1, j + 1, k + 1, Nx, Ny);
                const double dxp = CX[i + 1], dyp = CY[j + 1], dzp = CZ[k + 1];

                const int xcol  = static_cast<int>(j + k * Ny);
                const int ycolN = static_cast<int>((j + 1) + k * (Ny + 1));
                const int ycolS = static_cast<int>(j + k * (Ny + 1));
                const int zcolF = static_cast<int>(j + (k + 1) * Ny);
                const int zcolB = static_cast<int>(j + k * Ny);

                const double ue = u.Xvalue(i + 1, xcol), uw = u.Xvalue(i, xcol);
                const double vn = u.Yvalue(i, ycolN), vs = u.Yvalue(i, ycolS);
                const double wf = u.Zvalue(i, zcolF), wb = u.Zvalue(i, zcolB);

                const double ue_min = std::min(ue, 0.0), ue_max = std::max(ue, 0.0);
                const double uw_min = std::min(uw, 0.0), uw_max = std::max(uw, 0.0);
                const double vn_min = std::min(vn, 0.0), vn_max = std::max(vn, 0.0);
                const double vs_min = std::min(vs, 0.0), vs_max = std::max(vs, 0.0);
                const double wf_min = std::min(wf, 0.0), wf_max = std::max(wf, 0.0);
                const double wb_min = std::min(wb, 0.0), wb_max = std::max(wb, 0.0);

                double AE = ue_min / dxp, AW = -uw_max / dxp;
                double AN = vn_min / dyp, AS = -vs_max / dyp;
                double AF = wf_min / dzp, AB = -wb_max / dzp;
                double AP = (ue_max - uw_min) / dxp + (vn_max - vs_min) / dyp + (wf_max - wb_min) / dzp;

                if (i == 0) { AP -= uw_max / (2.0 * dxp); AW /= 2.0; }
                if (i == Nx - 1) { AE /= 2.0; AP += ue_min / (2.0 * dxp); }
                if (j == 0) { AP -= vs_max / (2.0 * dyp); AS /= 2.0; }
                if (j == Ny - 1) { AN /= 2.0; AP += vn_min / (2.0 * dyp); }
                if (k == 0) { AP -= wb_max / (2.0 * dzp); AB /= 2.0; }
                if (k == Nz - 1) { AF /= 2.0; AP += wf_min / (2.0 * dzp); }

                addTriplet(triplets, row, lin3D(i, j + 1, k + 1, Nx, Ny), AW);
                addTriplet(triplets, row, lin3D(i + 2, j + 1, k + 1, Nx, Ny), AE);
                addTriplet(triplets, row, lin3D(i + 1, j, k + 1, Nx, Ny), AS);
                addTriplet(triplets, row, lin3D(i + 1, j + 2, k + 1, Nx, Ny), AN);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k, Nx, Ny), AB);
                addTriplet(triplets, row, lin3D(i + 1, j + 1, k + 2, Nx, Ny), AF);
                addTriplet(triplets, row, row, AP);
            }
        }
    }
    return fromTriplets(n, n, triplets);
}

SpMat convectionUpwindTerm(const FaceVariable& u)
{
    const double d = u.Domain.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return convectionUpwindTerm1D(u);
    }
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D) || dimIs(d, eRadial_2D)) {
        return convectionUpwindTerm2D(u);
    }
    return convectionUpwindTerm3D(u);
}

std::tuple<SpMat, VectorXd>
convectionTvdTerm1D(const FaceVariable& u, const CellVariable& phi, const std::string& limiter)
{
    const auto         Nx = u.Domain.Dims[0];
    const int          n  = Nx + 2;
    const VectorXd&    CX = u.Domain.Cellsize.X;
    const FluxLimiter  FL = fluxLimiter(limiter);

    VectorXd dx(Nx + 1);
    for (int i = 0; i < Nx + 1; ++i) {
        dx(i) = 0.5 * (CX(i) + CX(i + 1));
    }
    VectorXd dphi(Nx + 1);
    for (int i = 0; i < Nx + 1; ++i) {
        dphi(i) = (phi.Value(i + 1, 0) - phi.Value(i, 0)) / dx(i);
    }
    // psi_p, psi_m are deferred-correction increments at faces (size Nx+1)
    VectorXd psi_p = VectorXd::Zero(Nx + 1);
    VectorXd psi_m = VectorXd::Zero(Nx + 1);
    for (int i = 1; i < Nx; ++i) { // faces 1..Nx-1 in 0-based (interior faces)
        const double rp = dphi(i - 1) / fsign(dphi(i));
        psi_p(i)        = 0.5 * FL(rp) * (phi.Value(i + 1, 0) - phi.Value(i, 0));
        const double rm = dphi(i) / fsign(dphi(i - 1));
        psi_m(i)        = 0.5 * FL(rm) * (phi.Value(i - 1, 0) - phi.Value(i, 0));
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(3 * Nx);
    VectorXd RHS = VectorXd::Zero(n);

    for (int i = 0; i < Nx; ++i) {
        const int    row = i + 1;
        const double dxp = CX(i + 1);
        const double ue  = u.Xvalue(i + 1, 0);
        const double uw  = u.Xvalue(i, 0);
        const double ue_min = std::min(ue, 0.0), ue_max = std::max(ue, 0.0);
        const double uw_min = std::min(uw, 0.0), uw_max = std::max(uw, 0.0);

        double AE = ue_min / dxp;
        double AW = -uw_max / dxp;
        double AP = (ue_max - uw_min) / dxp;
        if (i == 0) { AP -= uw_max / (2.0 * dxp); AW /= 2.0; }
        if (i == Nx - 1) { AE /= 2.0; AP += ue_min / (2.0 * dxp); }

        addTriplet(triplets, row, row - 1, AW);
        addTriplet(triplets, row, row, AP);
        addTriplet(triplets, row, row + 1, AE);

        // deferred-correction RHS: face i (east) = index i+1, face i (west) = index i
        RHS(row) = -(1.0 / dxp) *
                   ((ue_max * psi_p(i + 1) + ue_min * psi_m(i + 1)) -
                    (uw_max * psi_p(i) + uw_min * psi_m(i)));
    }
    return std::make_tuple(fromTriplets(n, n, triplets), RHS);
}

std::tuple<SpMat, VectorXd>
convectionTvdTerm2D(const FaceVariable& u, const CellVariable& phi, const std::string& limiter)
{
    const unsigned int Nx = u.Domain.Dims[0];
    const unsigned int Ny = u.Domain.Dims[1];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2));
    const VectorXd&    CX = u.Domain.Cellsize.X;
    const VectorXd&    CY = u.Domain.Cellsize.Y;
    const FluxLimiter  FL = fluxLimiter(limiter);

    // Start from the upwind operator, then add the deferred TVD correction.
    SpMat    M   = convectionUpwindTerm2D(u);
    VectorXd RHS = VectorXd::Zero(n);

    // face-distance arrays
    auto dxf = [&](int i) { return 0.5 * (CX(i) + CX(i + 1)); };
    auto dyf = [&](int j) { return 0.5 * (CY(j) + CY(j + 1)); };

    for (unsigned int j = 0; j < Ny; ++j) {
        for (unsigned int i = 0; i < Nx; ++i) {
            const Index  row = lin2D(i + 1, j + 1, Nx);
            const double dxp = CX[i + 1];
            const double dyp = CY[j + 1];

            // x-direction limiter increments at east/west faces of this cell
            auto psiX = [&](int face /*0..Nx*/, bool plus) -> double {
                if (face <= 0 || face >= static_cast<int>(Nx)) return 0.0;
                const double dphiL = (phi.Value(face, j + 1) - phi.Value(face - 1, j + 1)) / dxf(face - 1);
                const double dphiC = (phi.Value(face + 1, j + 1) - phi.Value(face, j + 1)) / dxf(face);
                if (plus) {
                    const double r = dphiL / fsign(dphiC);
                    return 0.5 * FL(r) * (phi.Value(face + 1, j + 1) - phi.Value(face, j + 1));
                }
                const double r = dphiC / fsign(dphiL);
                return 0.5 * FL(r) * (phi.Value(face - 1, j + 1) - phi.Value(face, j + 1));
            };
            auto psiY = [&](int face /*0..Ny*/, bool plus) -> double {
                if (face <= 0 || face >= static_cast<int>(Ny)) return 0.0;
                const double dphiL = (phi.Value(i + 1, face) - phi.Value(i + 1, face - 1)) / dyf(face - 1);
                const double dphiC = (phi.Value(i + 1, face + 1) - phi.Value(i + 1, face)) / dyf(face);
                if (plus) {
                    const double r = dphiL / fsign(dphiC);
                    return 0.5 * FL(r) * (phi.Value(i + 1, face + 1) - phi.Value(i + 1, face));
                }
                const double r = dphiC / fsign(dphiL);
                return 0.5 * FL(r) * (phi.Value(i + 1, face - 1) - phi.Value(i + 1, face));
            };

            const double ue = u.Xvalue(i + 1, j), uw = u.Xvalue(i, j);
            const double vn = u.Yvalue(i, j + 1), vs = u.Yvalue(i, j);
            const double ue_min = std::min(ue, 0.0), ue_max = std::max(ue, 0.0);
            const double uw_min = std::min(uw, 0.0), uw_max = std::max(uw, 0.0);
            const double vn_min = std::min(vn, 0.0), vn_max = std::max(vn, 0.0);
            const double vs_min = std::min(vs, 0.0), vs_max = std::max(vs, 0.0);

            const double divx = -(1.0 / dxp) *
                                ((ue_max * psiX(i + 1, true) + ue_min * psiX(i + 1, false)) -
                                 (uw_max * psiX(i, true) + uw_min * psiX(i, false)));
            const double divy = -(1.0 / dyp) *
                                ((vn_max * psiY(j + 1, true) + vn_min * psiY(j + 1, false)) -
                                 (vs_max * psiY(j, true) + vs_min * psiY(j, false)));
            RHS(row) = divx + divy;
        }
    }
    return std::make_tuple(M, RHS);
}

std::tuple<SpMat, VectorXd>
convectionTvdTerm(const FaceVariable& u, const CellVariable& phi, const std::string& limiter)
{
    const double d = u.Domain.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return convectionTvdTerm1D(u, phi, limiter);
    }
    return convectionTvdTerm2D(u, phi, limiter);
}

VectorXd convectionTvdRHS(const FaceVariable& u, const CellVariable& phi, const std::string& limiter)
{
    return std::get<1>(convectionTvdTerm(u, phi, limiter));
}

std::tuple<SpMat, VectorXd> transientTerm(const CellVariable& phi_old, double dt, double alfa)
{
    const auto   Nx = phi_old.Domain.Dims[0];
    const auto   Ny = phi_old.Domain.Dims[1];
    const auto   Nz = phi_old.Domain.Dims[2];
    const double d  = phi_old.Domain.Dimension;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        const int n = Nx + 2;
        std::vector<Eigen::Triplet<double>> triplets;
        VectorXd                            RHS = VectorXd::Zero(n);
        for (int i = 0; i < Nx; ++i) {
            const int row = i + 1;
            addTriplet(triplets, row, row, alfa / dt);
            RHS(row) = alfa * phi_old.Value(i + 1, 0) / dt;
        }
        return std::make_tuple(fromTriplets(n, n, triplets), RHS);
    }

    if (Ny > 1 && Nz <= 1) {
        const int n = static_cast<int>((Nx + 2) * (Ny + 2));
        std::vector<Eigen::Triplet<double>> triplets;
        VectorXd                            RHS = VectorXd::Zero(n);
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                const Index row = lin2D(i + 1, j + 1, Nx);
                addTriplet(triplets, row, row, alfa / dt);
                RHS(row) = alfa * phi_old.Value(i + 1, j + 1) / dt;
            }
        }
        return std::make_tuple(fromTriplets(n, n, triplets), RHS);
    }

    const int n = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));
    std::vector<Eigen::Triplet<double>> triplets;
    VectorXd                            RHS = VectorXd::Zero(n);
    for (int k = 0; k < Nz; ++k) {
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                const Index row = lin3D(i + 1, j + 1, k + 1, Nx, Ny);
                addTriplet(triplets, row, row, alfa / dt);
                RHS(row) = alfa * phi_old.Value(lin3D(i + 1, j + 1, k + 1, Nx, Ny), 0) / dt;
            }
        }
    }
    return std::make_tuple(fromTriplets(n, n, triplets), RHS);
}

SpMat linearSourceTerm(const CellVariable& k)
{
    const auto   Nx = k.Domain.Dims[0];
    const auto   Ny = k.Domain.Dims[1];
    const auto   Nz = k.Domain.Dims[2];
    const double d  = k.Domain.Dimension;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        const int n = Nx + 2;
        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(Nx);
        for (int i = 0; i < Nx; ++i) {
            addTriplet(triplets, i + 1, i + 1, k.Value(i + 1, 0));
        }
        return fromTriplets(n, n, triplets);
    }
    if (Ny > 1 && Nz <= 1) {
        const int n = static_cast<int>((Nx + 2) * (Ny + 2));
        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(Nx * Ny);
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                const Index row = lin2D(i + 1, j + 1, Nx);
                addTriplet(triplets, row, row, k.Value(i + 1, j + 1));
            }
        }
        return fromTriplets(n, n, triplets);
    }
    const int n = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(Nx * Ny * Nz);
    for (int kk = 0; kk < Nz; ++kk) {
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx; ++i) {
                const Index row = lin3D(i + 1, j + 1, kk + 1, Nx, Ny);
                addTriplet(triplets, row, row, k.Value(row, 0));
            }
        }
    }
    return fromTriplets(n, n, triplets);
}

SpMat linearSourceTerm(const MeshStructure& mesh, double beta)
{
    return linearSourceTerm(createCellVariable(mesh, beta));
}

VectorXd constantSourceTerm(const MeshStructure& mesh, double gamma)
{
    const auto Nx = mesh.Dims[0];
    const auto Ny = mesh.Dims[1];
    const auto Nz = mesh.Dims[2];
    VectorXd   rhs;
    if (Nz > 1) {
        rhs = VectorXd::Zero((Nx + 2) * (Ny + 2) * (Nz + 2));
        for (int k = 0; k < Nz; ++k)
            for (int j = 0; j < Ny; ++j)
                for (int i = 0; i < Nx; ++i)
                    rhs(lin3D(i + 1, j + 1, k + 1, Nx, Ny)) = gamma;
        return rhs;
    }
    if (Ny > 1) {
        rhs = VectorXd::Zero((Nx + 2) * (Ny + 2));
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i)
                rhs(lin2D(i + 1, j + 1, Nx)) = gamma;
        return rhs;
    }
    rhs = VectorXd::Zero(Nx + 2);
    for (int i = 0; i < Nx; ++i) rhs(i + 1) = gamma;
    return rhs;
}

VectorXd constantSourceTerm(const CellVariable& phi)
{
    const auto   Nx = phi.Domain.Dims[0];
    const auto   Ny = phi.Domain.Dims[1];
    const auto   Nz = phi.Domain.Dims[2];
    const double d  = phi.Domain.Dimension;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        VectorXd rhs = VectorXd::Zero(Nx + 2);
        for (int i = 0; i < Nx; ++i) rhs(i + 1) = phi.Value(i + 1, 0);
        return rhs;
    }
    if (Ny > 1 && Nz <= 1) {
        VectorXd rhs = VectorXd::Zero((Nx + 2) * (Ny + 2));
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i)
                rhs(lin2D(i + 1, j + 1, Nx)) = phi.Value(i + 1, j + 1);
        return rhs;
    }
    VectorXd rhs = VectorXd::Zero((Nx + 2) * (Ny + 2) * (Nz + 2));
    for (int k = 0; k < Nz; ++k)
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                const Index row = lin3D(i + 1, j + 1, k + 1, Nx, Ny);
                rhs(row)        = phi.Value(row, 0);
            }
    return rhs;
}

FaceVariable gradientTerm(const CellVariable& phi)
{
    const double d  = phi.Domain.Dimension;
    const auto   Nx = phi.Domain.Dims[0];
    const auto   Ny = phi.Domain.Dims[1];
    const auto   Nz = phi.Domain.Dims[2];
    const VectorXd& CX = phi.Domain.Cellsize.X;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        MatrixXd xval(Nx + 1, 1);
        for (int i = 0; i < Nx + 1; ++i) {
            const double dx = 0.5 * (CX(i) + CX(i + 1));
            xval(i, 0)      = (phi.Value(i + 1, 0) - phi.Value(i, 0)) / dx;
        }
        return FaceVariable(phi.Domain, xval);
    }
    if (Ny > 1 && Nz <= 1) {
        const VectorXd& CY = phi.Domain.Cellsize.Y;
        MatrixXd        xval(Nx + 1, Ny);
        MatrixXd        yval(Nx, Ny + 1);
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx + 1; ++i) {
                const double dx = 0.5 * (CX(i) + CX(i + 1));
                xval(i, j)      = (phi.Value(i + 1, j + 1) - phi.Value(i, j + 1)) / dx;
            }
        for (int j = 0; j < Ny + 1; ++j)
            for (int i = 0; i < Nx; ++i) {
                const double dy = 0.5 * (CY(j) + CY(j + 1));
                yval(i, j)      = (phi.Value(i + 1, j + 1) - phi.Value(i + 1, j)) / dy;
            }
        return FaceVariable(phi.Domain, xval, yval);
    }
    // 3D
    const VectorXd& CY = phi.Domain.Cellsize.Y;
    const VectorXd& CZ = phi.Domain.Cellsize.Z;
    MatrixXd        xval(Nx + 1, Ny * Nz);
    MatrixXd        yval(Nx, (Ny + 1) * Nz);
    MatrixXd        zval(Nx, Ny * (Nz + 1));
    auto cell = [&](int i, int j, int k) { return phi.Value(lin3D(i, j, k, Nx, Ny), 0); };
    for (int k = 0; k < Nz; ++k)
        for (int j = 0; j < Ny; ++j) {
            const int col = j + k * Ny;
            for (int i = 0; i < Nx + 1; ++i) {
                const double dx = 0.5 * (CX(i) + CX(i + 1));
                xval(i, col)    = (cell(i + 1, j + 1, k + 1) - cell(i, j + 1, k + 1)) / dx;
            }
        }
    for (int k = 0; k < Nz; ++k)
        for (int j = 0; j < Ny + 1; ++j) {
            const int col = j + k * (Ny + 1);
            for (int i = 0; i < Nx; ++i) {
                const double dy = 0.5 * (CY(j) + CY(j + 1));
                yval(i, col)    = (cell(i + 1, j + 1, k + 1) - cell(i + 1, j, k + 1)) / dy;
            }
        }
    for (int k = 0; k < Nz + 1; ++k)
        for (int j = 0; j < Ny; ++j) {
            const int col = j + k * Ny;
            for (int i = 0; i < Nx; ++i) {
                const double dz = 0.5 * (CZ(k) + CZ(k + 1));
                zval(i, col)    = (cell(i + 1, j + 1, k + 1) - cell(i + 1, j + 1, k)) / dz;
            }
        }
    return FaceVariable(phi.Domain, xval, yval, zval);
}

VectorXd divergenceTerm(const FaceVariable& F)
{
    const double d  = F.Domain.Dimension;
    const auto   Nx = F.Domain.Dims[0];
    const auto   Ny = F.Domain.Dims[1];
    const auto   Nz = F.Domain.Dims[2];
    const VectorXd& CX = F.Domain.Cellsize.X;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        VectorXd rhs = VectorXd::Zero(Nx + 2);
        for (int i = 0; i < Nx; ++i) {
            rhs(i + 1) = (F.Xvalue(i + 1, 0) - F.Xvalue(i, 0)) / CX(i + 1);
        }
        return rhs;
    }
    if (Ny > 1 && Nz <= 1) {
        const VectorXd& CY = F.Domain.Cellsize.Y;
        VectorXd        rhs = VectorXd::Zero((Nx + 2) * (Ny + 2));
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                const double dx = (F.Xvalue(i + 1, j) - F.Xvalue(i, j)) / CX(i + 1);
                const double dy = (F.Yvalue(i, j + 1) - F.Yvalue(i, j)) / CY(j + 1);
                rhs(lin2D(i + 1, j + 1, Nx)) = dx + dy;
            }
        return rhs;
    }
    const VectorXd& CY = F.Domain.Cellsize.Y;
    const VectorXd& CZ = F.Domain.Cellsize.Z;
    VectorXd        rhs = VectorXd::Zero((Nx + 2) * (Ny + 2) * (Nz + 2));
    for (int k = 0; k < Nz; ++k)
        for (int j = 0; j < Ny; ++j)
            for (int i = 0; i < Nx; ++i) {
                const int xcol  = static_cast<int>(j + k * Ny);
                const int ycolN = static_cast<int>((j + 1) + k * (Ny + 1));
                const int ycolS = static_cast<int>(j + k * (Ny + 1));
                const int zcolF = static_cast<int>(j + (k + 1) * Ny);
                const int zcolB = static_cast<int>(j + k * Ny);
                const double dx = (F.Xvalue(i + 1, xcol) - F.Xvalue(i, xcol)) / CX(i + 1);
                const double dy = (F.Yvalue(i, ycolN) - F.Yvalue(i, ycolS)) / CY(j + 1);
                const double dz = (F.Zvalue(i, zcolF) - F.Zvalue(i, zcolB)) / CZ(k + 1);
                rhs(lin3D(i + 1, j + 1, k + 1, Nx, Ny)) = dx + dy + dz;
            }
    return rhs;
}

CellVariable ddtTerm(const CellVariable& phi, const CellVariable& phi_old, double dt,
                     const BoundaryCondition& BC)
{
    const MatrixXd diff = (interiorValues(phi) - interiorValues(phi_old)) / dt;
    return createCellVariable(phi.Domain, diff, &BC);
}

} // namespace CFVTool
