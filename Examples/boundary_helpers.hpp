// Short ways to fill a boundary condition a dphi/dn + b phi = c, shared by the examples.
#ifndef CFVTOOL_EXAMPLES_BOUNDARY_HELPERS_H
#define CFVTOOL_EXAMPLES_BOUNDARY_HELPERS_H

#include "cfvtool.h"

// Fixed value on `count` boundary cells, starting at `first`.
inline void setDirichlet(CFVTool::sBC &side, double value, Eigen::Index first, Eigen::Index count)
{
    side.A.col(0).segment(first, count).setZero();
    side.B.col(0).segment(first, count).setOnes();
    side.C.col(0).segment(first, count).setConstant(value);
}

// Fixed value on one side of the domain.
inline void setDirichlet(CFVTool::sBC &side, double value)
{
    side.A.setZero();
    side.B.setOnes();
    side.C.setConstant(value);
}

#endif
