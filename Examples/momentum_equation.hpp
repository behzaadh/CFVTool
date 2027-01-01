// MATLAB: matlab/Examples/External/SteadyLidDrivenCavityProblem/Functions/MomentumEq.m
//
// Steady momentum equations on a collocated Cartesian 2D grid, shared by the channel flow
// and lid-driven cavity examples:
//
//     div(rho u U) - div(mu grad U) = -dp/dx      (and the same for V with dp/dy)
//
// Convection is first-order upwind and uses the face velocity of the previous iteration.
#ifndef CFVTOOL_EXAMPLES_MOMENTUM_EQUATION_H
#define CFVTOOL_EXAMPLES_MOMENTUM_EQUATION_H

#include "cfvtool.h"

struct MomentumSolution
{
    CFVTool::CellVariable U, V;
    CFVTool::CellVariable U_aP, V_aP; // matrix diagonal times cell volume, for RhieChow
};

namespace detail
{

    // Solve one component. Under-relaxation: (aP / relax) U = ... + (1 - relax) / relax aP U_old.
    inline CFVTool::CellVariable solveComponent(const CFVTool::SpMat &transport, const CFVTool::MatrixXd &dp,
                                                const CFVTool::CellVariable &old,
                                                const CFVTool::BoundaryCondition &BC, double relax,
                                                CFVTool::CellVariable &aP)
    {
        using namespace CFVTool;
        const MeshStructure &mesh = old.Domain;
        const auto bc = boundaryCondition(BC);

        SpMat M = transport + std::get<0>(bc);
        const VectorXd diagonal = M.diagonal();
        const double extra = (1.0 - relax) / relax;
        M += SpMat((extra * diagonal).asDiagonal());

        const VectorXd rhs = std::get<1>(bc) - constantSourceTerm(createCellVariable(mesh, dp)) +
                             extra * diagonal.cwiseProduct(old.Value.reshaped());

        const CellVariable padded(mesh, diagonal.reshaped(old.Value.rows(), old.Value.cols()));
        aP = createCellVariable(mesh, interiorValues(padded * cellVolume(mesh)));
        return solvePDE(mesh, M, rhs);
    }

} // namespace detail

inline MomentumSolution solveMomentum(const CFVTool::CellVariable &U_old, const CFVTool::CellVariable &V_old,
                                      const CFVTool::BoundaryCondition &U_BC,
                                      const CFVTool::BoundaryCondition &V_BC,
                                      const CFVTool::CellVector &gradP, const CFVTool::FaceVariable &mu,
                                      const CFVTool::FaceVariable &faceVelocity, double rho, double relax)
{
    using namespace CFVTool;
    const SpMat transport = rho * convectionUpwindTerm(faceVelocity) - diffusionTerm(mu);

    MomentumSolution s;
    s.U = detail::solveComponent(transport, gradP.Xvalue, U_old, U_BC, relax, s.U_aP);
    s.V = detail::solveComponent(transport, gradP.Yvalue, V_old, V_BC, relax, s.V_aP);
    return s;
}

// Fixed value on one side of the domain.
inline void setDirichlet(CFVTool::sBC &side, double value)
{
    side.A.setZero();
    side.B.setOnes();
    side.C.setConstant(value);
}

#endif
