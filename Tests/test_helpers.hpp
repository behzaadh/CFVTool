// Meshes and reproducible fields shared by the operator tests.
#ifndef CFVTOOL_TEST_HELPERS_H
#define CFVTOOL_TEST_HELPERS_H

#include "cfvtool.h"

#include <cmath>
#include <string>
#include <vector>

namespace
{

    using namespace CFVTool;

    inline VectorXd faces(double start, const std::vector<double> &widths)
    {
        VectorXd f(widths.size() + 1);
        f(0) = start;
        for (std::size_t i = 0; i < widths.size(); ++i)
            f(i + 1) = f(i) + widths[i];
        return f;
    }

    struct NamedMesh
    {
        std::string name;
        MeshStructure mesh;
    };

    inline int rankOf(const MeshStructure &m) { return static_cast<int>(m.Dimension); }

    /** One small non-uniform mesh per geometry. The radius starts away from the axis. */
    inline std::vector<NamedMesh> allMeshes()
    {
        VectorXd r = faces(0.5, {0.1, 0.25, 0.15, 0.3, 0.2, 0.1});
        VectorXd y = faces(0.4, {0.2, 0.1, 0.3, 0.15, 0.2});
        VectorXd z = faces(0.0, {0.3, 0.2, 0.4, 0.1});
        return {{"Cartesian1D", createMesh1D(r).MS},
                {"Cylindrical1D", createMeshCylindrical1D(r).MS},
                {"Spherical1D", createMeshSpherical1D(r).MS},
                {"Cartesian2D", createMesh2D(r, y).MS},
                {"Cylindrical2D", createMeshCylindrical2D(r, y).MS},
                {"Radial2D", createMeshRadial2D(r, y).MS},
                {"Cartesian3D", createMesh3D(r, y, z).MS},
                {"Cylindrical3D", createMeshCylindrical3D(r, y, z).MS},
                {"Spherical3D", createMeshSpherical3D(r, y, z).MS}};
    }

    /** Reproducible values in [lo, hi] without structure. */
    inline void scramble(MatrixXd &m, double lo, double hi, int seed)
    {
        for (Eigen::Index i = 0; i < m.size(); ++i)
        {
            const double s = std::sin(12.9898 * (i + 1) + 78.233 * seed) * 43758.5453;
            m.data()[i] = lo + (hi - lo) * (s - std::floor(s));
        }
    }

    inline FaceVariable scrambledFaces(const MeshStructure &m, double lo, double hi)
    {
        FaceVariable f = createFaceVariable(m, 0.0);
        scramble(f.Xvalue, lo, hi, 1);
        scramble(f.Yvalue, lo, hi, 2);
        scramble(f.Zvalue, lo, hi, 3);
        return f;
    }

    inline CellVariable scrambledCells(const MeshStructure &m, double lo, double hi)
    {
        CellVariable c = createCellVariable(m, 1.0);
        scramble(c.Value, lo, hi, 4);
        return c;
    }

    inline VectorXd flat(const CellVariable &c) { return VectorXd::Map(c.Value.data(), c.Value.size()); }

    inline double maxError(const VectorXd &a, const VectorXd &b) { return (a - b).cwiseAbs().maxCoeff(); }

    inline std::vector<sBC *> sides(BoundaryCondition &BC)
    {
        std::vector<sBC *> s = {&BC.Left, &BC.Right};
        if (rankOf(BC.Domain) > 1)
            s.insert(s.end(), {&BC.Bottom, &BC.Top});
        if (rankOf(BC.Domain) > 2)
            s.insert(s.end(), {&BC.Back, &BC.Front});
        return s;
    }

    inline void setDirichlet(sBC &side, double value)
    {
        side.A.setZero();
        side.B.setOnes();
        side.C.setConstant(value);
    }

} // namespace

#endif
