/**
 * @file GridGeometry.hpp
 * @brief Dimension-independent indexing and metric factors for structured meshes.
 *
 * @details
 * Every finite-volume operator has the same form in every supported geometry:
 *
 * \f[
 * (\nabla\cdot\mathbf{F})_P = \sum_{axes} \left(a_{hi} F_{hi} - a_{lo} F_{lo}\right),
 * \qquad a_f = \frac{A_f}{V_P}
 * \f]
 *
 * and a face gradient is \f$(\phi_{hi}-\phi_{lo})/(h\,\Delta)\f$, where \f$h\f$ converts a
 * coordinate step to a length (\f$r\f$ for \f$\theta\f$, \f$r\sin\theta\f$ for \f$\phi\f$).
 * `GridGeometry` supplies \f$a_{lo}\f$, \f$a_{hi}\f$, \f$h\f$ and the storage indices, so an
 * operator is written once instead of once per geometry.
 *
 * | Geometry | axis 0 | axis 1 | axis 2 |
 * |----------|--------|--------|--------|
 * | Cartesian | \f$x\f$ | \f$y\f$ | \f$z\f$ |
 * | Cylindrical 1D/2D | \f$r\f$ | \f$z\f$ | |
 * | Radial 2D | \f$r\f$ | \f$\theta\f$ | |
 * | Cylindrical 3D | \f$r\f$ | \f$\theta\f$ | \f$z\f$ |
 * | Spherical 1D/3D | \f$r\f$ | \f$\theta\f$ (polar) | \f$\phi\f$ |
 *
 * Cell indices passed to these functions are zero-based interior indices; \f$-1\f$ and
 * \f$N\f$ address the ghost layer.
 */

#ifndef CFVTOOL_GRID_GEOMETRY_H
#define CFVTOOL_GRID_GEOMETRY_H

#include "cfvtool.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace CFVTool
{
    namespace internal
    {

        using Eigen::Index;

        /** @brief One cell and its two neighbours along one axis. */
        struct AxisStencil
        {
            Index lo, P, hi;       ///< padded cell indices
            Index faceLo, faceHi;  ///< face indices in the matching `FaceVariable` component
            double wLo, wP, wHi;   ///< cell widths in coordinate units
            double areaLo, areaHi; ///< face area divided by cell volume
            double scale;          ///< physical length per coordinate unit
            bool atLo, atHi;       ///< cell touches the low/high domain boundary
        };

        class GridGeometry
        {
        public:
            explicit GridGeometry(const MeshStructure &mesh) : mesh_(mesh)
            {
                const double d = mesh.Dimension;
                if (dimIs(d, eCartesian_1D))
                {
                    rank = 1;
                }
                else if (dimIs(d, eCylindrical_1D))
                {
                    rank = 1;
                    radial_ = Radial::Cylinder;
                }
                else if (dimIs(d, eSpherical_1D))
                {
                    rank = 1;
                    radial_ = Radial::Shell;
                }
                else if (dimIs(d, eCartesian_2D))
                {
                    rank = 2;
                }
                else if (dimIs(d, eCylindrical_2D))
                {
                    rank = 2;
                    radial_ = Radial::Cylinder;
                }
                else if (dimIs(d, eRadial_2D))
                {
                    rank = 2;
                    radial_ = Radial::Cylinder;
                    angular_ = true;
                }
                else if (dimIs(d, eCartesian_3D))
                {
                    rank = 3;
                }
                else if (dimIs(d, eCylindrical_3D))
                {
                    rank = 3;
                    radial_ = Radial::Cylinder;
                    angular_ = true;
                }
                else if (dimIs(d, eSpherical_3D))
                {
                    rank = 3;
                    radial_ = Radial::Sphere;
                    angular_ = true;
                }
                else
                {
                    throw std::invalid_argument("CFVTool: unknown mesh geometry tag " + std::to_string(d));
                }

                n[0] = mesh.Dims[0];
                n[1] = rank > 1 ? mesh.Dims[1] : 1;
                n[2] = rank > 2 ? mesh.Dims[2] : 1;

                stride[0] = 1;
                stride[1] = n[0] + 2;
                stride[2] = stride[1] * (n[1] + 2);
            }

            int rank = 0;                ///< number of coordinate axes
            int n[3] = {1, 1, 1};        ///< interior cells per axis (1 for unused axes)
            Index stride[3] = {1, 1, 1}; ///< padded index step per axis

            /** @brief Number of interior cells. */
            Index interiorSize() const { return static_cast<Index>(n[0]) * n[1] * n[2]; }

            /** @brief Number of cells including ghosts, i.e. the size of the linear system. */
            Index paddedSize() const
            {
                return static_cast<Index>(n[0] + 2) * (rank > 1 ? n[1] + 2 : 1) * (rank > 2 ? n[2] + 2 : 1);
            }

            /** @brief Rows and columns of `CellVariable::Value` (3D fields are stored flat). */
            Index paddedRows() const { return rank == 3 ? paddedSize() : n[0] + 2; }
            Index paddedCols() const { return rank == 2 ? n[1] + 2 : 1; }

            /** @brief Rows and columns of an interior array (3D fields are stored flat). */
            Index interiorRows() const { return rank == 3 ? interiorSize() : n[0]; }
            Index interiorCols() const { return rank == 2 ? n[1] : 1; }

            /** @brief Index of a cell in padded storage. */
            Index cell(int i, int j, int k) const
            {
                return (i + 1) + (rank > 1 ? (j + 1) * stride[1] : 0) + (rank > 2 ? (k + 1) * stride[2] : 0);
            }

            /** @brief Index of a cell in interior storage. */
            Index interior(int i, int j, int k) const
            {
                return i + static_cast<Index>(n[0]) * (j + static_cast<Index>(n[1]) * k);
            }

            /** @brief Index of a face normal to \p axis; the index along \p axis counts faces. */
            Index face(int axis, int i, int j, int k) const
            {
                return i + static_cast<Index>(n[0] + (axis == 0)) * (j + static_cast<Index>(n[1] + (axis == 1)) * k);
            }

            Index faceStride(int axis) const
            {
                return axis == 0 ? 1 : axis == 1 ? n[0]
                                                 : static_cast<Index>(n[0]) * n[1];
            }

            Index faceRows(int axis) const { return n[0] + (axis == 0); }
            Index faceCols(int axis) const
            {
                return static_cast<Index>(n[1] + (axis == 1)) * (n[2] + (axis == 2));
            }

            /** @brief Cell widths along \p axis, ghosts included. */
            const VectorXd &width(int axis) const
            {
                return axis == 0 ? mesh_.Cellsize.X : axis == 1 ? mesh_.Cellsize.Y
                                                                : mesh_.Cellsize.Z;
            }

            /** @brief Physical length per coordinate unit along \p axis, at cell centre \f$(i,j)\f$. */
            double scale(int axis, int i, int j) const
            {
                if (axis == 0 || !angular_)
                {
                    return 1.0;
                }
                const double r = mesh_.Cellcenters.X[i];
                if (axis == 1)
                {
                    return r;
                }
                return radial_ == Radial::Sphere ? r * std::sin(mesh_.Cellcenters.Y[j]) : 1.0;
            }

            /**
             * @brief Volume of an interior cell.
             *
             * Per unit depth for Cartesian 1D/2D, per unit length for cylindrical 1D and radial 2D.
             * Consistent with `stencil`, so that a flux divergence integrates to the boundary flux.
             */
            double volume(int i, int j, int k) const
            {
                const double pi = 3.14159265358979323846;
                if (radial_ == Radial::Shell)
                {
                    return 4.0 * pi * shellVolume(i);
                }
                double v = width(0)[i + 1];
                if (rank > 1)
                    v *= scale(1, i, j) * width(1)[j + 1];
                if (rank > 2)
                    v *= scale(2, i, j) * width(2)[k + 1];
                if (radial_ == Radial::Cylinder && !angular_)
                {
                    v *= 2.0 * pi * mesh_.Cellcenters.X[i];
                }
                return v;
            }

            /** @brief Neighbour indices and metric factors of an interior cell along \p axis. */
            AxisStencil stencil(int axis, int i, int j, int k) const
            {
                const int q = axis == 0 ? i : axis == 1 ? j
                                                        : k;
                const VectorXd &w = width(axis);

                AxisStencil s;
                s.P = cell(i, j, k);
                s.lo = s.P - stride[axis];
                s.hi = s.P + stride[axis];
                s.faceLo = face(axis, i, j, k);
                s.faceHi = s.faceLo + faceStride(axis);
                s.wLo = w[q];
                s.wP = w[q + 1];
                s.wHi = w[q + 2];
                s.atLo = q == 0;
                s.atHi = q == n[axis] - 1;
                s.scale = scale(axis, i, j);
                s.areaLo = s.areaHi = 1.0 / (s.scale * s.wP);

                if (axis == 0 && radial_ != Radial::None)
                {
                    const double rw = mesh_.Facecenters.X[i];
                    const double re = mesh_.Facecenters.X[i + 1];
                    const double rp = mesh_.Cellcenters.X[i];
                    if (radial_ == Radial::Cylinder)
                    {
                        s.areaLo = rw / (rp * s.wP);
                        s.areaHi = re / (rp * s.wP);
                    }
                    else
                    {
                        // Spherical 1D uses the exact shell volume; spherical 3D uses the midpoint
                        // value r_P^2 dr. Both follow MATLAB FVTool.
                        const double volume = radial_ == Radial::Shell ? shellVolume(i) : rp * rp * s.wP;
                        s.areaLo = rw * rw / volume;
                        s.areaHi = re * re / volume;
                    }
                }
                else if (axis == 1 && radial_ == Radial::Sphere)
                {
                    const double sinP = std::sin(mesh_.Cellcenters.Y[j]);
                    s.areaLo *= std::sin(mesh_.Facecenters.Y[j]) / sinP;
                    s.areaHi *= std::sin(mesh_.Facecenters.Y[j + 1]) / sinP;
                }
                return s;
            }

            /** @brief Call `f(i, j, k)` for every interior cell. */
            template <typename F>
            void forEachCell(F f) const
            {
                for (int k = 0; k < n[2]; ++k)
                    for (int j = 0; j < n[1]; ++j)
                        for (int i = 0; i < n[0]; ++i)
                            f(i, j, k);
            }

            /**
             * @brief Call `f(face, lo, hi, q, i, j)` for every face normal to \p axis.
             *
             * `face` is the face index, `lo`/`hi` the padded cells on either side and `q` the face
             * number along the axis (0 and N are domain boundaries).
             */
            template <typename F>
            void forEachFace(int axis, F f) const
            {
                for (int k = 0; k < n[2] + (axis == 2); ++k)
                    for (int j = 0; j < n[1] + (axis == 1); ++j)
                        for (int i = 0; i < n[0] + (axis == 0); ++i)
                        {
                            const Index hi = cell(i, j, k);
                            f(face(axis, i, j, k), hi - stride[axis], hi, axis == 0 ? i : axis == 1 ? j
                                                                                                    : k,
                              i, j);
                        }
            }

        private:
            enum class Radial
            {
                None,
                Cylinder,
                Shell,
                Sphere
            };

            /** @brief Exact volume of spherical shell \p i per unit solid angle. */
            double shellVolume(int i) const
            {
                const double rw = mesh_.Facecenters.X[i];
                const double re = mesh_.Facecenters.X[i + 1];
                return (re * re * re - rw * rw * rw) / 3.0;
            }

            const MeshStructure &mesh_;
            Radial radial_ = Radial::None;
            bool angular_ = false; ///< axis 1 is an angle
        };

        /** @brief Component of a face field normal to \p axis. */
        inline MatrixXd &faceComponent(FaceVariable &f, int axis)
        {
            return axis == 0 ? f.Xvalue : axis == 1 ? f.Yvalue
                                                    : f.Zvalue;
        }

        /** @brief Raw face values normal to \p axis, after checking that the size matches the mesh. */
        inline const double *faceData(const GridGeometry &g, const FaceVariable &f, int axis)
        {
            const MatrixXd &m = axis == 0 ? f.Xvalue : axis == 1 ? f.Yvalue
                                                                 : f.Zvalue;
            if (m.rows() != g.faceRows(axis) || m.cols() != g.faceCols(axis))
            {
                throw std::invalid_argument("CFVTool: face field size does not match its mesh");
            }
            return m.data();
        }

        /** @brief Raw padded cell values, after checking that the size matches the mesh. */
        inline const double *cellData(const GridGeometry &g, const CellVariable &c)
        {
            if (c.Value.size() != g.paddedSize())
            {
                throw std::invalid_argument("CFVTool: cell field size does not match its mesh");
            }
            return c.Value.data();
        }

        /** @brief Uninitialized face field with every component sized for the mesh. */
        inline FaceVariable makeFaceVariable(const GridGeometry &g, const MeshStructure &mesh)
        {
            FaceVariable f;
            f.Domain = mesh;
            for (int axis = 0; axis < g.rank; ++axis)
            {
                faceComponent(f, axis).resize(g.faceRows(axis), g.faceCols(axis));
            }
            return f;
        }

    } // namespace internal
} // namespace CFVTool

#endif
