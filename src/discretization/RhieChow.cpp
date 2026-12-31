/**
 * @file RhieChow.cpp
 * @brief Rhie-Chow interpolation, following `matlab/Utilities/RhieChow.m`.
 */

#include "discretization/RhieChow.hpp"
#include "discretization/Discretization.hpp"
#include "fields/FieldOperations.hpp"

#include <stdexcept>

namespace CFVTool {

FaceVariable RhieChow(const CellVariable& U, const CellVariable& V,
                      const CellVariable& U_aP, const CellVariable& V_aP,
                      const CellVariable& P,
                      const CellVariable& dPdx, const CellVariable& dPdy)
{
    if (!dimIs(P.Domain.Dimension, eCartesian_2D)) {
        throw std::invalid_argument("RhieChow: only Cartesian 2D meshes are supported");
    }

    const FaceVariable volume = arithmeticMean(cellVolume(P.Domain));
    const FaceVariable gradP  = gradientTerm(P);

    MatrixXd correctionX = (arithmeticMean(dPdx) - gradP).Xvalue;
    MatrixXd correctionY = (arithmeticMean(dPdy) - gradP).Yvalue;
    correctionX.col(0).setZero();
    correctionX.col(correctionX.cols() - 1).setZero();
    correctionY.row(0).setZero();
    correctionY.row(correctionY.rows() - 1).setZero();

    FaceVariable velocity = arithmeticMean(U);
    velocity.Yvalue       = arithmeticMean(V).Yvalue;
    velocity.Xvalue.array() +=
        volume.Xvalue.array() / arithmeticMean(U_aP).Xvalue.array() * correctionX.array();
    velocity.Yvalue.array() +=
        volume.Yvalue.array() / arithmeticMean(V_aP).Yvalue.array() * correctionY.array();

    velocity.Xvalue.row(0).setZero();
    velocity.Xvalue.row(velocity.Xvalue.rows() - 1).setZero();
    velocity.Yvalue.col(0).setZero();
    velocity.Yvalue.col(velocity.Yvalue.cols() - 1).setZero();
    return velocity;
}

} // namespace CFVTool
