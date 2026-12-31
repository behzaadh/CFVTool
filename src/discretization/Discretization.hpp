/**
 * @file Discretization.hpp
 * @brief Finite-volume discretization of diffusion, convection, transient, and source terms.
 *
 * @details
 * Each function returns a sparse matrix \(\mathbf{M}\) such that \(\mathbf{M}\boldsymbol{\phi}\)
 * approximates the spatial operator applied to the field (sources may return RHS vectors).
 *
 * Stencil derivations: @ref discretization_operators.
 * Assembly implementation: `Discretization.cpp` using @ref sparse_assembly.
 *
 * @see diffusionTerm, convectionTerm, transientTerm
 */

#ifndef CFVTOOL_DISCRETIZATION_H
#define CFVTOOL_DISCRETIZATION_H

#include "cfvtool.h"
#include <string>

namespace CFVTool {

struct FaceVariable;
struct CellVariable;
struct CellVector;

/**
 * @defgroup cfvtool_discretization Discretization operators
 * @brief Sparse-matrix assembly for PDE terms.
 * @{
 */

/**
 * @brief Dispatch diffusion \(\nabla\cdot(D\nabla\phi)\) by mesh geometry.
 * @param D Face diffusivity from `harmonicMean`.
 */
SpMat diffusionTerm(const FaceVariable& D);

/** @brief 1D Cartesian diffusion stencil (tridiagonal). */
SpMat diffusionTerm1D(const FaceVariable& D);
/** @brief 2D five-point diffusion stencil. */
SpMat diffusionTerm2D(const FaceVariable& D);
/** @brief 3D seven-point diffusion stencil. */
SpMat diffusionTerm3D(const FaceVariable& D);
/** @brief 1D diffusion with cylindrical metric \(r_f/r_P\). */
SpMat diffusionTermCylindrical1D(const FaceVariable& D);
/** @brief 1D diffusion with spherical volume \( \frac{4}{3}\pi(r_e^3-r_w^3)\). */
SpMat diffusionTermSpherical1D(const FaceVariable& D);

/**
 * @brief Dispatch central-difference convection \(\nabla\cdot(\mathbf{u}\phi)\).
 * @param u Face velocity components (`Xvalue`, `Yvalue`, `Zvalue`).
 */
SpMat convectionTerm(const FaceVariable& u);
/** @brief 1D central convection. */
SpMat convectionTerm1D(const FaceVariable& u);
/** @brief 2D: sum of \(x\) and \(y\) central convection matrices. */
SpMat convectionTerm2D(const FaceVariable& u);
/** @brief 3D convection (Cartesian). */
SpMat convectionTerm3D(const FaceVariable& u);

/** @brief Dispatch upwind convection (monotone, advection-dominated). */
SpMat convectionUpwindTerm(const FaceVariable& u);
/** @brief 1D upwind convection matrix. */
SpMat convectionUpwindTerm1D(const FaceVariable& u);
/** @brief 2D upwind convection matrix. */
SpMat convectionUpwindTerm2D(const FaceVariable& u);
/** @brief 3D upwind convection matrix. */
SpMat convectionUpwindTerm3D(const FaceVariable& u);

/**
 * @brief TVD limited convection: deferred-correction matrix \(M\) plus explicit RHS.
 * @param u Face velocity.
 * @param phi Current field (for limiter ratios).
 * @param limiter Limiter name (`"SUPERBEE"`, `"MinMod"`, `"VanLeer"`, …).
 * @return `(M, RHS)` where the higher-order correction lives in `RHS`.
 */
std::tuple<SpMat, VectorXd>
convectionTvdTerm(const FaceVariable& u, const CellVariable& phi, const std::string& limiter = "SUPERBEE");
std::tuple<SpMat, VectorXd>
convectionTvdTerm1D(const FaceVariable& u, const CellVariable& phi, const std::string& limiter);
std::tuple<SpMat, VectorXd>
convectionTvdTerm2D(const FaceVariable& u, const CellVariable& phi, const std::string& limiter);

/** @brief Explicit TVD higher-order correction RHS only (for IMEX iterations). */
VectorXd convectionTvdRHS(const FaceVariable& u, const CellVariable& phi, const std::string& limiter = "SUPERBEE");

/**
 * @brief Implicit Euler transient term \(\alpha(\phi^{n+1}-\phi^n)/\Delta t\).
 * @param phi_old Previous time level.
 * @param dt Time step \(\Delta t\).
 * @param alfa Transient coefficient \(\alpha\) (default 1).
 * @return `(M_trans, b_trans)` — add to system matrix and RHS.
 */
std::tuple<SpMat, VectorXd> transientTerm(const CellVariable& phi_old, double dt, double alfa = 1.0);

/**
 * @brief Linear source \(k\phi\) — diagonal matrix from coefficient field \p k.
 * Works for 1D/2D/3D using interior cell values of \p k.
 */
SpMat linearSourceTerm(const CellVariable& k);

/** @brief Linear source \(\beta\phi\) — constant coefficient over the mesh. */
SpMat linearSourceTerm(const MeshStructure& mesh, double beta);

/**
 * @brief Constant source \(\gamma\) — uniform dense RHS vector over the mesh.
 */
VectorXd constantSourceTerm(const MeshStructure& mesh, double gamma);

/** @brief Constant (explicit) source RHS from a cell field \p phi. */
VectorXd constantSourceTerm(const CellVariable& phi);

/** @brief Face gradient \(\nabla\phi\) using ghost values (calculus). */
FaceVariable gradientTerm(const CellVariable& phi);

/** @brief Divergence of a face flux \(\nabla\cdot\mathbf{F}\) as an RHS vector (calculus). */
VectorXd divergenceTerm(const FaceVariable& F);

/**
 * @brief Time derivative term as a cell field \((\phi-\phi_{old})/\Delta t\).
 */
CellVariable ddtTerm(const CellVariable& phi, const CellVariable& phi_old, double dt,
                     const BoundaryCondition& BC);

/** @} */ // cfvtool_discretization

} // namespace CFVTool

#endif // CFVTOOL_DISCRETIZATION_H
