/**
 * @file RhieChow.cpp
 * @brief Rhie-Chow interpolation, following `matlab/Utilities/RhieChow.m`.
 */

#include "discretization/RhieChow.hpp"
#include "discretization/Discretization.hpp"
#include "fields/FieldOperations.hpp"

#include <stdexcept>

namespace CFVTool
{

    FaceVariable RhieChow(const CellVariable &U, const CellVariable &V,
                          const CellVariable &U_aP, const CellVariable &V_aP,
                          const CellVariable &P,
                          const CellVariable &dPdx, const CellVariable &dPdy)
    {
        if (!dimIs(P.Domain.Dimension, eCartesian_2D))
        {
            throw std::invalid_argument("RhieChow: only Cartesian 2D meshes are supported");
        }

        const FaceVariable volume = arithmeticMean(cellVolume(P.Domain));
        const FaceVariable gradP = gradientTerm(P);

        FaceVariable velocity = arithmeticMean(U) + volume / arithmeticMean(U_aP) * (arithmeticMean(dPdx) - gradP);
        velocity.Yvalue = (arithmeticMean(V) + volume / arithmeticMean(V_aP) * (arithmeticMean(dPdy) - gradP)).Yvalue;

        velocity.Xvalue.row(0).setZero();
        velocity.Xvalue.row(velocity.Xvalue.rows() - 1).setZero();
        velocity.Yvalue.col(0).setZero();
        velocity.Yvalue.col(velocity.Yvalue.cols() - 1).setZero();
        return velocity;
    }

} // namespace CFVTool
