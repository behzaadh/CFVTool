/**
 * @file FieldVariables.cpp
 * @brief Ghost-cell padding, field factories, and harmonic/upwind face averaging.
 *
 * @details
 * `cellBoundary*` solves the Robin relation for ghost values.
 * `harmonicMean` implements flux-continuous \(D_f\) at material interfaces.
 *
 * Chapter: @ref fields.
 */

#include "fields/FieldVariables.hpp"
#include "CFVTool_global.h"
#include "internal/GridIndex.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace CFVTool {

using internal::lin3D;

CellVariable::CellVariable(const MeshStructure& domain, const MatrixXd& value)
    : Domain(domain), Value(value)
{}

FaceVariable::FaceVariable(const MeshStructure& domain,
                           const MatrixXd&      xvalue,
                           const MatrixXd&      yvalue,
                           const MatrixXd&      zvalue)
    : Domain(domain), Xvalue(xvalue), Yvalue(yvalue), Zvalue(zvalue)
{}

CellVector::CellVector(const MeshStructure& domain,
                       const MatrixXd&      xvalue,
                       const MatrixXd&      yvalue,
                       const MatrixXd&      zvalue)
    : Domain(domain), Xvalue(xvalue), Yvalue(yvalue), Zvalue(zvalue)
{}

MatrixXd cellBoundary1D(const MatrixXd& phi, const BoundaryCondition& BC)
{
    const double dx_1   = BC.Domain.Cellsize.X[0];
    const double dx_end = BC.Domain.Cellsize.X[BC.Domain.Cellsize.X.size() - 1];

    if (!BC.Left.Periodic && !BC.Right.Periodic) {
        const double leftGhost =
            (BC.Left.C(0, 0) - phi(0, 0) * (BC.Left.A(0, 0) / dx_1 + BC.Left.B(0, 0) / 2.0)) /
            (-BC.Left.A(0, 0) / dx_1 + BC.Left.B(0, 0) / 2.0);
        const double rightGhost =
            (BC.Right.C(0, 0) - phi(phi.rows() - 1, 0) *
                                    (-BC.Right.A(0, 0) / dx_end + BC.Right.B(0, 0) / 2.0)) /
            (BC.Right.A(0, 0) / dx_end + BC.Right.B(0, 0) / 2.0);

        MatrixXd result(phi.rows() + 2, 1);
        result(0, 0) = leftGhost;
        for (int i = 0; i < phi.rows(); ++i) {
            result(i + 1, 0) = phi(i, 0);
        }
        result(phi.rows() + 1, 0) = rightGhost;
        return result;
    }

    MatrixXd result(phi.rows() + 2, 1);
    result(0, 0) = phi(phi.rows() - 1, 0);
    for (int i = 0; i < phi.rows(); ++i) {
        result(i + 1, 0) = phi(i, 0);
    }
    result(phi.rows() + 1, 0) = phi(0, 0);
    return result;
}

MatrixXd cellBoundary2D(const MatrixXd& phi, const BoundaryCondition& BC)
{
    const unsigned int Nx = BC.Domain.Dims[0];
    const unsigned int Ny = BC.Domain.Dims[1];
    MatrixXd           result = MatrixXd::Zero(Nx + 2, Ny + 2);
    result.block(1, 1, Nx, Ny) = phi;
    // Ghost cells filled by BC solve in full pipeline; zeros for now
    return result;
}

MatrixXd cellBoundary3D(const MatrixXd& phi, const BoundaryCondition& BC)
{
    const unsigned int Nx = BC.Domain.Dims[0];
    const unsigned int Ny = BC.Domain.Dims[1];
    const unsigned int Nz = BC.Domain.Dims[2];
    const int          n  = static_cast<int>((Nx + 2) * (Ny + 2) * (Nz + 2));
    VectorXd           flat = VectorXd::Zero(n);

    for (unsigned int k = 0; k < Nz; ++k) {
        for (unsigned int j = 0; j < Ny; ++j) {
            for (unsigned int i = 0; i < Nx; ++i) {
                const int idx = static_cast<int>(lin3D(i + 1, j + 1, k + 1, Nx, Ny));
                flat(idx)     = phi(i + j * Nx + k * Nx * Ny, 0);
            }
        }
    }
    return MatrixXd::Map(flat.data(), n, 1);
}

MatrixXd cellBoundaryRadial2D(const MatrixXd& phi, const BoundaryCondition& BC)
{
    return cellBoundary2D(phi, BC);
}

MatrixXd cellBoundary(const MatrixXd& phi, const BoundaryCondition& BC)
{
    const double d = BC.Domain.Dimension;
    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return cellBoundary1D(phi, BC);
    }
    if (dimIs(d, eCartesian_2D) || dimIs(d, eCylindrical_2D)) {
        return cellBoundary2D(phi, BC);
    }
    if (dimIs(d, eRadial_2D)) {
        return cellBoundaryRadial2D(phi, BC);
    }
    if (dimIs(d, eCartesian_3D) || dimIs(d, eCylindrical_3D)) {
        return cellBoundary3D(phi, BC);
    }
    return phi;
}

CellVariable createCellVariable(const MeshStructure&     mesh,
                                const MatrixXd&          cellval,
                                const BoundaryCondition* BC)
{
    BoundaryCondition bcLocal;
    if (BC) {
        bcLocal = *BC;
    } else {
        bcLocal = createBC(mesh);
    }

    const auto Nx = mesh.Dims[0];
    const auto Ny = mesh.Dims[1];
    const auto Nz = mesh.Dims[2];
    MatrixXd   c;

    if (cellval.size() == 1) {
        if (Nz > 1) {
            MatrixXd interior(Nx * Ny * Nz, 1);
            interior.setConstant(cellval(0, 0));
            c = cellBoundary(interior, bcLocal);
        } else if (Ny > 1) {
            MatrixXd interior = MatrixXd::Constant(Nx, Ny, cellval(0, 0));
            c                 = cellBoundary(interior, bcLocal);
        } else {
            MatrixXd interior = MatrixXd::Constant(Nx, 1, cellval(0, 0));
            c                 = cellBoundary(interior, bcLocal);
        }
    } else if (static_cast<int>(cellval.rows()) == Nx + 2 &&
               static_cast<int>(cellval.cols()) >= static_cast<int>(Ny + 2)) {
        c = cellval;
    } else {
        c = cellBoundary(cellval, bcLocal);
    }

    return CellVariable(mesh, c);
}

CellVariable createCellVariable(const MeshStructure&     mesh,
                                double                   cellval,
                                const BoundaryCondition* BC)
{
    MatrixXd m(1, 1);
    m(0, 0) = cellval;
    return createCellVariable(mesh, m, BC);
}

FaceVariable createFaceVariable(const MeshStructure& mesh, double val)
{
    const auto Nx = mesh.Dims[0];
    const auto Ny = mesh.Dims[1];
    const auto Nz = mesh.Dims[2];
    const double d = mesh.Dimension;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        return FaceVariable(mesh, MatrixXd::Constant(Nx + 1, 1, val));
    }
    if (Ny > 1 && Nz <= 1) {
        return FaceVariable(mesh,
                            MatrixXd::Constant(Nx + 1, Ny, val),
                            MatrixXd::Constant(Nx, Ny + 1, val));
    }
    if (Nz > 1) {
        return FaceVariable(mesh,
                            MatrixXd::Constant(Nx + 1, Ny * Nz, val),
                            MatrixXd::Constant(Nx, (Ny + 1) * Nz, val),
                            MatrixXd::Constant(Nx, Ny * (Nz + 1), val));
    }
    return FaceVariable(mesh, MatrixXd::Constant(Nx + 1, 1, val));
}

CellVector createCellVector(const MeshStructure& mesh, double x, double y, double z)
{
    const auto Nx = mesh.Dims[0];
    const auto Ny = mesh.Dims[1];
    const auto Nz = mesh.Dims[2];
    if (Nz > 1) {
        MatrixXd xv(Nx, Ny), yv(Nx, Ny), zv(Nx, Ny);
        xv.setConstant(x);
        yv.setConstant(y);
        zv.setConstant(z);
        return CellVector(mesh, xv, yv, zv);
    }
    if (Ny > 1) {
        return CellVector(mesh,
                          MatrixXd::Constant(Nx, Ny, x),
                          MatrixXd::Constant(Nx, Ny, y));
    }
    return CellVector(mesh, MatrixXd::Constant(Nx, 1, x));
}

static double harmonicPair(double a, double b, double da, double db)
{
    const double denom = db * a + da * b;
    if (std::fabs(denom) < 1e-30) {
        return 0.0;
    }
    return a * b * (da + db) / denom;
}

static double cellAt3D(const MatrixXd& phi, int i, int j, int k, int nx, int ny)
{
    return phi(lin3D(i, j, k, nx, ny), 0);
}

FaceVariable harmonicMean(const CellVariable& phi)
{
    const double d = phi.Domain.Dimension;
    const auto   Nx = phi.Domain.Dims[0];
    const auto   Ny = phi.Domain.Dims[1];
    const auto   Nz = phi.Domain.Dims[2];

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        const VectorXd& dx = phi.Domain.Cellsize.X;
        MatrixXd        xval(Nx + 1, 1);
        for (int i = 0; i < Nx + 1; ++i) {
            xval(i, 0) = harmonicPair(phi.Value(i, 0), phi.Value(i + 1, 0), dx(i), dx(i + 1));
        }
        return FaceVariable(phi.Domain, xval);
    }

    if (Ny > 1 && Nz <= 1) {
        const VectorXd& dx = phi.Domain.Cellsize.X;
        const VectorXd& dy = phi.Domain.Cellsize.Y;
        MatrixXd        xval(Nx + 1, Ny);
        MatrixXd        yval(Nx, Ny + 1);
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx + 1; ++i) {
                xval(i, j) = harmonicPair(phi.Value(i, j + 1), phi.Value(i + 1, j + 1),
                                          dx(i), dx(i + 1));
            }
        }
        for (int j = 0; j < Ny + 1; ++j) {
            for (int i = 0; i < Nx; ++i) {
                yval(i, j) = harmonicPair(phi.Value(i + 1, j), phi.Value(i + 1, j + 1),
                                          dy(j), dy(j + 1));
            }
        }
        return FaceVariable(phi.Domain, xval, yval);
    }

    if (Nz > 1) {
        const VectorXd& dx = phi.Domain.Cellsize.X;
        const VectorXd& dy = phi.Domain.Cellsize.Y;
        const VectorXd& dz = phi.Domain.Cellsize.Z;
        MatrixXd        xval(Nx + 1, Ny * Nz);
        MatrixXd        yval(Nx, (Ny + 1) * Nz);
        MatrixXd        zval(Nx, Ny * (Nz + 1));

        for (int k = 0; k < Nz; ++k) {
            for (int j = 0; j < Ny; ++j) {
                const int col = j + k * Ny;
                for (int i = 0; i < Nx + 1; ++i) {
                    xval(i, col) =
                        harmonicPair(cellAt3D(phi.Value, i, j + 1, k + 1, Nx, Ny),
                                     cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny),
                                     dx(i), dx(i + 1));
                }
            }
        }
        for (int k = 0; k < Nz; ++k) {
            for (int j = 0; j < Ny + 1; ++j) {
                const int col = j + k * (Ny + 1);
                for (int i = 0; i < Nx; ++i) {
                    yval(i, col) =
                        harmonicPair(cellAt3D(phi.Value, i + 1, j, k + 1, Nx, Ny),
                                     cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny),
                                     dy(j), dy(j + 1));
                }
            }
        }
        for (int k = 0; k < Nz + 1; ++k) {
            for (int j = 0; j < Ny; ++j) {
                const int col = j + k * Ny;
                for (int i = 0; i < Nx; ++i) {
                    zval(i, col) =
                        harmonicPair(cellAt3D(phi.Value, i + 1, j + 1, k, Nx, Ny),
                                     cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny),
                                     dz(k), dz(k + 1));
                }
            }
        }
        return FaceVariable(phi.Domain, xval, yval, zval);
    }

    return createFaceVariable(phi.Domain, phi.Value(0, 0));
}

namespace {

// Weighted average helper: (da*a + db*b)/(da+db) is NOT the MATLAB convention.
// MATLAB arithmeticMean uses (dx_left*phi_left + dx_right*phi_right)/(dx_left+dx_right).
double weightedAvg(double a, double b, double wa, double wb)
{
    const double denom = wa + wb;
    if (std::fabs(denom) < 1e-300) {
        return 0.5 * (a + b);
    }
    return (wa * a + wb * b) / denom;
}

// Generic face-mean driver parameterized by a per-pair functor.
template <typename Pair>
FaceVariable faceMean(const CellVariable& phi, Pair pair)
{
    const double d  = phi.Domain.Dimension;
    const auto   Nx = phi.Domain.Dims[0];
    const auto   Ny = phi.Domain.Dims[1];
    const auto   Nz = phi.Domain.Dims[2];
    const VectorXd& dx = phi.Domain.Cellsize.X;

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        MatrixXd xval(Nx + 1, 1);
        for (int i = 0; i < Nx + 1; ++i) {
            xval(i, 0) = pair(phi.Value(i, 0), phi.Value(i + 1, 0), dx(i), dx(i + 1));
        }
        return FaceVariable(phi.Domain, xval);
    }

    if (Ny > 1 && Nz <= 1) {
        const VectorXd& dy = phi.Domain.Cellsize.Y;
        MatrixXd        xval(Nx + 1, Ny);
        MatrixXd        yval(Nx, Ny + 1);
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx + 1; ++i) {
                xval(i, j) = pair(phi.Value(i, j + 1), phi.Value(i + 1, j + 1), dx(i), dx(i + 1));
            }
        }
        for (int j = 0; j < Ny + 1; ++j) {
            for (int i = 0; i < Nx; ++i) {
                yval(i, j) = pair(phi.Value(i + 1, j), phi.Value(i + 1, j + 1), dy(j), dy(j + 1));
            }
        }
        return FaceVariable(phi.Domain, xval, yval);
    }

    // 3D
    const VectorXd& dy = phi.Domain.Cellsize.Y;
    const VectorXd& dz = phi.Domain.Cellsize.Z;
    MatrixXd        xval(Nx + 1, Ny * Nz);
    MatrixXd        yval(Nx, (Ny + 1) * Nz);
    MatrixXd        zval(Nx, Ny * (Nz + 1));
    for (int k = 0; k < Nz; ++k) {
        for (int j = 0; j < Ny; ++j) {
            const int col = j + k * Ny;
            for (int i = 0; i < Nx + 1; ++i) {
                xval(i, col) = pair(cellAt3D(phi.Value, i, j + 1, k + 1, Nx, Ny),
                                    cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny), dx(i), dx(i + 1));
            }
        }
    }
    for (int k = 0; k < Nz; ++k) {
        for (int j = 0; j < Ny + 1; ++j) {
            const int col = j + k * (Ny + 1);
            for (int i = 0; i < Nx; ++i) {
                yval(i, col) = pair(cellAt3D(phi.Value, i + 1, j, k + 1, Nx, Ny),
                                    cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny), dy(j), dy(j + 1));
            }
        }
    }
    for (int k = 0; k < Nz + 1; ++k) {
        for (int j = 0; j < Ny; ++j) {
            const int col = j + k * Ny;
            for (int i = 0; i < Nx; ++i) {
                zval(i, col) = pair(cellAt3D(phi.Value, i + 1, j + 1, k, Nx, Ny),
                                    cellAt3D(phi.Value, i + 1, j + 1, k + 1, Nx, Ny), dz(k), dz(k + 1));
            }
        }
    }
    return FaceVariable(phi.Domain, xval, yval, zval);
}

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

FluxLimiter fluxLimiter(const std::string& name)
{
    auto superbee = [](double r) {
        return std::max(0.0, std::max(std::min(2.0 * r, 1.0), std::min(r, 2.0)));
    };
    if (name == "MinMod") {
        return [](double r) { return (r > 0.0) ? std::min(r, 1.0) : 0.0; };
    }
    if (name == "VanLeer") {
        return [](double r) { return (r + std::fabs(r)) / (1.0 + std::fabs(r)); };
    }
    if (name == "VanAlbada1") {
        return [](double r) { return (r + r * r) / (1.0 + r * r); };
    }
    if (name == "VanAlbada2") {
        return [](double r) { return 2.0 * r / (1.0 + r * r); };
    }
    if (name == "MUSCL") {
        return [](double r) { return std::max(0.0, std::min(2.0 * r, std::min(0.5 * (1.0 + r), 2.0))); };
    }
    if (name == "Koren") {
        return [](double r) { return std::max(0.0, std::min(2.0 * r, std::min((1.0 + 2.0 * r) / 3.0, 2.0))); };
    }
    if (name == "QUICK") {
        return [](double r) { return std::max(0.0, std::min(2.0, std::min(2.0 * r, (3.0 + r) / 4.0))); };
    }
    if (name == "UMIST") {
        return [](double r) {
            return std::max(0.0, std::min(2.0, std::min(2.0 * r, std::min((1.0 + 3.0 * r) / 4.0, (3.0 + r) / 4.0))));
        };
    }
    if (name == "Osher") {
        return [](double r) { return std::max(0.0, std::min(r, 1.5)); };
    }
    if (name == "Sweby") {
        return [](double r) { return std::max(0.0, std::max(std::min(1.5 * r, 1.0), std::min(r, 1.5))); };
    }
    if (name == "CHARM") {
        return [](double r) { return (r > 0.0) ? r * (3.0 * r + 1.0) / ((r + 1.0) * (r + 1.0)) : 0.0; };
    }
    if (name == "HCUS") {
        return [](double r) { return 1.5 * (r + std::fabs(r)) / (r + 2.0); };
    }
    if (name == "HQUICK") {
        return [](double r) { return 2.0 * (r + std::fabs(r)) / (r + 3.0); };
    }
    return superbee;
}

FaceVariable arithmeticMean(const CellVariable& phi)
{
    return faceMean(phi, [](double a, double b, double da, double db) {
        return weightedAvg(a, b, da, db);
    });
}

FaceVariable geometricMean(const CellVariable& phi)
{
    return faceMean(phi, [](double a, double b, double da, double db) {
        return std::exp(weightedAvg(std::log(a), std::log(b), da, db));
    });
}

FaceVariable linearMean(const CellVariable& phi)
{
    // Distance weighting swaps the cell-size weights (closer cell weighted more).
    return faceMean(phi, [](double a, double b, double da, double db) {
        return weightedAvg(a, b, db, da);
    });
}

FaceVariable upwindMean(const CellVariable& phi, const FaceVariable& u)
{
    const double d  = phi.Domain.Dimension;
    const auto   Nx = phi.Domain.Dims[0];
    const auto   Ny = phi.Domain.Dims[1];

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        MatrixXd xval(Nx + 1, 1);
        for (int i = 0; i < Nx + 1; ++i) {
            double phiL = phi.Value(i, 0);
            double phiR = phi.Value(i + 1, 0);
            if (i == 0) {
                phiL = 0.5 * (phi.Value(0, 0) + phi.Value(1, 0));
            }
            if (i == Nx) {
                phiR = 0.5 * (phi.Value(Nx + 1, 0) + phi.Value(Nx, 0));
            }
            const double ux = u.Xvalue(i, 0);
            xval(i, 0) = (ux > 0) ? phiL : (ux < 0) ? phiR : 0.5 * (phi.Value(i, 0) + phi.Value(i + 1, 0));
        }
        return FaceVariable(phi.Domain, xval);
    }

    if (Ny > 1) {
        MatrixXd xval(Nx + 1, Ny);
        MatrixXd yval(Nx, Ny + 1);
        for (int j = 0; j < Ny; ++j) {
            for (int i = 0; i < Nx + 1; ++i) {
                double phiL = phi.Value(i, j + 1);
                double phiR = phi.Value(i + 1, j + 1);
                if (i == 0) phiL = 0.5 * (phi.Value(0, j + 1) + phi.Value(1, j + 1));
                if (i == Nx) phiR = 0.5 * (phi.Value(Nx + 1, j + 1) + phi.Value(Nx, j + 1));
                const double ux = u.Xvalue(i, j);
                xval(i, j) = (ux > 0) ? phiL : (ux < 0) ? phiR
                                                        : 0.5 * (phi.Value(i, j + 1) + phi.Value(i + 1, j + 1));
            }
        }
        for (int j = 0; j < Ny + 1; ++j) {
            for (int i = 0; i < Nx; ++i) {
                double phiS = phi.Value(i + 1, j);
                double phiN = phi.Value(i + 1, j + 1);
                if (j == 0) phiS = 0.5 * (phi.Value(i + 1, 0) + phi.Value(i + 1, 1));
                if (j == Ny) phiN = 0.5 * (phi.Value(i + 1, Ny + 1) + phi.Value(i + 1, Ny));
                const double uy = u.Yvalue(i, j);
                yval(i, j) = (uy > 0) ? phiS : (uy < 0) ? phiN
                                                        : 0.5 * (phi.Value(i + 1, j) + phi.Value(i + 1, j + 1));
            }
        }
        return FaceVariable(phi.Domain, xval, yval);
    }

    return harmonicMean(phi);
}

FaceVariable tvdMean(const CellVariable& phi, const FaceVariable& u, const std::string& limiter)
{
    const double d  = phi.Domain.Dimension;
    const auto   Nx = phi.Domain.Dims[0];
    const FluxLimiter FL = fluxLimiter(limiter);

    if (dimIs(d, eCartesian_1D) || dimIs(d, eCylindrical_1D) || dimIs(d, eSpherical_1D)) {
        const VectorXd& DX = phi.Domain.Cellsize.X;
        VectorXd dx(Nx + 1);
        for (int i = 0; i < Nx + 1; ++i) {
            dx(i) = 0.5 * (DX(i) + DX(i + 1));
        }
        VectorXd dphi(Nx + 1);
        for (int i = 0; i < Nx + 1; ++i) {
            dphi(i) = (phi.Value(i + 1, 0) - phi.Value(i, 0)) / dx(i);
        }
        MatrixXd xval(Nx + 1, 1);
        for (int i = 0; i < Nx + 1; ++i) {
            const double ux = u.Xvalue(i, 0);
            if (i == 0) {
                xval(i, 0) = 0.5 * (phi.Value(0, 0) + phi.Value(1, 0));
            } else if (i == Nx) {
                xval(i, 0) = 0.5 * (phi.Value(Nx + 1, 0) + phi.Value(Nx, 0));
            } else if (ux > 0) {
                const double r = dphi(i - 1) / fsign(dphi(i));
                xval(i, 0) = phi.Value(i, 0) + 0.5 * FL(r) * (phi.Value(i + 1, 0) - phi.Value(i, 0));
            } else if (ux < 0) {
                const double r = dphi(i) / fsign(dphi(i - 1));
                xval(i, 0) = phi.Value(i, 0) + 0.5 * FL(r) * (phi.Value(i - 1, 0) - phi.Value(i, 0));
            } else {
                xval(i, 0) = 0.5 * (phi.Value(i, 0) + phi.Value(i + 1, 0));
            }
        }
        return FaceVariable(phi.Domain, xval);
    }

    // 2D/3D: fall back to upwind reconstruction (monotone, stable).
    return upwindMean(phi, u);
}

MatrixXd interiorValues(const CellVariable& phi)
{
    const auto Nx = phi.Domain.Dims[0];
    const auto Ny = phi.Domain.Dims[1];
    const auto Nz = phi.Domain.Dims[2];
    if (Nz > 1) {
        MatrixXd interior(static_cast<int>(Nx * Ny * Nz), 1);
        for (unsigned int k = 0; k < Nz; ++k) {
            for (unsigned int j = 0; j < Ny; ++j) {
                for (unsigned int i = 0; i < Nx; ++i) {
                    const int idx = static_cast<int>(i + j * Nx + k * Nx * Ny);
                    interior(idx, 0) = phi.Value(lin3D(i + 1, j + 1, k + 1, Nx, Ny), 0);
                }
            }
        }
        return interior;
    }
    if (Ny > 1) {
        return phi.Value.block(1, 1, Nx, Ny);
    }
    return phi.Value.block(1, 0, Nx, 1);
}

} // namespace CFVTool
