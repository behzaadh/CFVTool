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
 * `GridGeometry` supplies the sizes and storage indices. `StaticGeometry` adds \f$a_{lo}\f$,
 * \f$a_{hi}\f$ and \f$h\f$. Its coordinate system is a template parameter and the axis is an
 * `Axis<N>`, so the compiler generates loops without geometry tests for every mesh type, while an
 * operator is still written only once:
 *
 * @code
 * withGeometry(mesh, [&](const auto &g) {          // the only test of mesh.Dimension
 *     g.forEachAxis([&](auto axis) {               // Axis<0>, Axis<1>, ...
 *         g.forEachCell([&](int i, int j, int k) {
 *             const AxisStencil s = g.stencil(axis, i, j, k);
 *             ...
 * @endcode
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
#include <type_traits>
#include <utility>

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

        /** @brief Number of a coordinate axis as a type. Converts to `int`. */
        template <int N>
        using Axis = std::integral_constant<int, N>;

        /** @brief How face areas and cell volumes depend on the first coordinate. */
        enum class Radial
        {
            None,     ///< Cartesian
            Cylinder, ///< area grows with \f$r\f$
            Shell,    ///< full sphere, exact shell volume (spherical 1D)
            Sphere    ///< area grows with \f$r^2\f$, midpoint volume (spherical 3D)
        };

        /**
         * @brief Coordinate system of a mesh as a type.
         * @tparam Rank    Number of coordinate axes.
         * @tparam R       Dependence on the radius.
         * @tparam Angular Whether axis 1 is an angle.
         */
        template <int Rank, Radial R, bool Angular>
        struct Metric
        {
            static constexpr int rank = Rank;
            static constexpr Radial radial = R;
            static constexpr bool angular = Angular;
        };

        /** @brief Call \p f with the `Metric` that belongs to a geometry tag such as `eCartesian_2D`. */
        template <typename F>
        auto withMetric(double d, F f)
        {
            if (dimIs(d, eCartesian_1D))
                return f(Metric<1, Radial::None, false>{});
            if (dimIs(d, eCylindrical_1D))
                return f(Metric<1, Radial::Cylinder, false>{});
            if (dimIs(d, eSpherical_1D))
                return f(Metric<1, Radial::Shell, false>{});
            if (dimIs(d, eCartesian_2D))
                return f(Metric<2, Radial::None, false>{});
            if (dimIs(d, eCylindrical_2D))
                return f(Metric<2, Radial::Cylinder, false>{});
            if (dimIs(d, eRadial_2D))
                return f(Metric<2, Radial::Cylinder, true>{});
            if (dimIs(d, eCartesian_3D))
                return f(Metric<3, Radial::None, false>{});
            if (dimIs(d, eCylindrical_3D))
                return f(Metric<3, Radial::Cylinder, true>{});
            if (dimIs(d, eSpherical_3D))
                return f(Metric<3, Radial::Sphere, true>{});
            throw std::invalid_argument("CFVTool: unknown mesh geometry tag " + std::to_string(d));
        }

        /** @brief Sizes and storage indices of a mesh, for code that does not need the metric factors. */
        class GridGeometry
        {
        public:
            explicit GridGeometry(const MeshStructure &mesh)
                : GridGeometry(mesh, withMetric(mesh.Dimension, [](auto metric)
                                                { return decltype(metric)::rank; }))
            {
            }

        protected:
            GridGeometry(const MeshStructure &mesh, int axes) : rank(axes), mesh_(mesh)
            {
                n[0] = mesh.Dims[0];
                n[1] = rank > 1 ? mesh.Dims[1] : 1;
                n[2] = rank > 2 ? mesh.Dims[2] : 1;

                stride[0] = 1;
                stride[1] = n[0] + 2;
                stride[2] = stride[1] * (n[1] + 2);
            }

        public:
            int rank;                    ///< number of coordinate axes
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

            /** @brief Call `f(i, j, k)` for every interior cell. */
            template <typename F>
            void forEachCell(F f) const
            {
                for (int k = 0; k < n[2]; ++k)
                    for (int j = 0; j < n[1]; ++j)
                        for (int i = 0; i < n[0]; ++i)
                            f(i, j, k);
            }

        protected:
            const MeshStructure &mesh_;
        };

        /** @brief `GridGeometry` with metric factors, for a coordinate system known at compile time. */
        template <typename M>
        class StaticGeometry : public GridGeometry
        {
        public:
            static constexpr int rank = M::rank;
            static constexpr int stencilSize = 2 * rank + 1; ///< a cell and its neighbours

            explicit StaticGeometry(const MeshStructure &mesh) : GridGeometry(mesh, M::rank) {}

            /** @brief Call `f(Axis<0>{})`, `f(Axis<1>{})`, ... for every axis of the mesh. */
            template <typename F>
            void forEachAxis(F f) const
            {
                callForAxes(f, std::make_integer_sequence<int, rank>{});
            }

            /** @brief Index of a cell in padded storage. */
            Index cell(int i, int j, int k) const
            {
                Index c = i + 1;
                if constexpr (rank > 1)
                    c += (j + 1) * stride[1];
                if constexpr (rank > 2)
                    c += (k + 1) * stride[2];
                return c;
            }

            /** @brief Physical length per coordinate unit along an axis, at cell centre \f$(i,j)\f$. */
            template <int A>
            double scale(Axis<A>, [[maybe_unused]] int i, [[maybe_unused]] int j) const
            {
                if constexpr (A == 1 && M::angular)
                    return mesh_.Cellcenters.X[i];
                else if constexpr (A == 2 && M::radial == Radial::Sphere)
                    return mesh_.Cellcenters.X[i] * std::sin(mesh_.Cellcenters.Y[j]);
                else
                    return 1.0;
            }

            /**
             * @brief Volume of an interior cell.
             *
             * Per unit depth for Cartesian 1D/2D, per unit length for cylindrical 1D and radial 2D.
             * Consistent with `stencil`, so that a flux divergence integrates to the boundary flux.
             */
            double volume(int i, [[maybe_unused]] int j, [[maybe_unused]] int k) const
            {
                constexpr double pi = 3.14159265358979323846;
                if constexpr (M::radial == Radial::Shell)
                {
                    return 4.0 * pi * shellVolume(i);
                }
                else
                {
                    double v = width(0)[i + 1];
                    if constexpr (rank > 1)
                        v *= scale(Axis<1>{}, i, j) * width(1)[j + 1];
                    if constexpr (rank > 2)
                        v *= scale(Axis<2>{}, i, j) * width(2)[k + 1];
                    if constexpr (M::radial == Radial::Cylinder && !M::angular)
                        v *= 2.0 * pi * mesh_.Cellcenters.X[i];
                    return v;
                }
            }

            /** @brief Neighbour indices and metric factors of an interior cell along an axis. */
            template <int A>
            AxisStencil stencil(Axis<A> axis, int i, int j, int k) const
            {
                const int q = along(axis, i, j, k);
                const VectorXd &w = width(A);

                AxisStencil s;
                s.P = cell(i, j, k);
                s.lo = s.P - stride[A];
                s.hi = s.P + stride[A];
                s.faceLo = face(A, i, j, k);
                s.faceHi = s.faceLo + faceStride(A);
                s.wLo = w[q];
                s.wP = w[q + 1];
                s.wHi = w[q + 2];
                s.atLo = q == 0;
                s.atHi = q == n[A] - 1;
                s.scale = scale(axis, i, j);
                s.areaLo = s.areaHi = 1.0 / (s.scale * s.wP);

                if constexpr (A == 0 && M::radial != Radial::None)
                {
                    const double rw = mesh_.Facecenters.X[i];
                    const double re = mesh_.Facecenters.X[i + 1];
                    const double rp = mesh_.Cellcenters.X[i];
                    if constexpr (M::radial == Radial::Cylinder)
                    {
                        s.areaLo = rw / (rp * s.wP);
                        s.areaHi = re / (rp * s.wP);
                    }
                    else
                    {
                        // Spherical 1D uses the exact shell volume; spherical 3D uses the midpoint
                        // value r_P^2 dr. Both follow MATLAB FVTool.
                        const double volume = M::radial == Radial::Shell ? shellVolume(i) : rp * rp * s.wP;
                        s.areaLo = rw * rw / volume;
                        s.areaHi = re * re / volume;
                    }
                }
                else if constexpr (A == 1 && M::radial == Radial::Sphere)
                {
                    const double sinP = std::sin(mesh_.Cellcenters.Y[j]);
                    s.areaLo *= std::sin(mesh_.Facecenters.Y[j]) / sinP;
                    s.areaHi *= std::sin(mesh_.Facecenters.Y[j + 1]) / sinP;
                }
                return s;
            }

            /**
             * @brief Call `f(face, lo, hi, q, i, j)` for every face normal to an axis.
             *
             * `face` is the face index, `lo`/`hi` the padded cells on either side and `q` the face
             * number along the axis (0 and N are domain boundaries).
             */
            template <int A, typename F>
            void forEachFace(Axis<A> axis, F f) const
            {
                for (int k = 0; k < n[2] + (A == 2); ++k)
                    for (int j = 0; j < n[1] + (A == 1); ++j)
                        for (int i = 0; i < n[0] + (A == 0); ++i)
                        {
                            const Index hi = cell(i, j, k);
                            f(face(A, i, j, k), hi - stride[A], hi, along(axis, i, j, k), i, j);
                        }
            }

            /** @brief The cell index that counts along an axis. */
            template <int A>
            static constexpr int along(Axis<A>, int i, int j, int k)
            {
                return A == 0 ? i : A == 1 ? j
                                           : k;
            }

        private:
            template <typename F, int... A>
            static void callForAxes(F &f, std::integer_sequence<int, A...>)
            {
                (f(Axis<A>{}), ...);
            }

            /** @brief Exact volume of spherical shell \p i per unit solid angle. */
            double shellVolume(int i) const
            {
                const double rw = mesh_.Facecenters.X[i];
                const double re = mesh_.Facecenters.X[i + 1];
                return (re * re * re - rw * rw * rw) / 3.0;
            }
        };

        /** @brief Call \p f with the `StaticGeometry` of a mesh and return its result. */
        template <typename F>
        auto withGeometry(const MeshStructure &mesh, F f)
        {
            return withMetric(mesh.Dimension, [&](auto metric)
                              { return f(StaticGeometry<decltype(metric)>(mesh)); });
        }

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

        /**
         * @brief Check that `A`, `B` and `C` of every boundary have one value per boundary face.
         *
         * Eigen does not check indices in release builds, so a wrong size would read other memory.
         */
        inline void checkBoundarySizes(const GridGeometry &g, const BoundaryCondition &BC)
        {
            const auto check = [](const char *side, const sBC &s, Index rows, Index cols)
            {
                const std::pair<char, const MatrixXd *> arrays[] = {{'A', &s.A}, {'B', &s.B}, {'C', &s.C}};
                for (const auto &[name, m] : arrays)
                {
                    if (m->rows() != rows || m->cols() != cols)
                    {
                        throw std::invalid_argument(
                            std::string("CFVTool: boundary array ") + side + "." + name + " is " +
                            std::to_string(m->rows()) + " x " + std::to_string(m->cols()) + ", but the mesh needs " +
                            std::to_string(rows) + " x " + std::to_string(cols));
                    }
                }
            };
            check("Left", BC.Left, g.n[1], g.n[2]);
            check("Right", BC.Right, g.n[1], g.n[2]);
            if (g.rank > 1)
            {
                check("Bottom", BC.Bottom, g.n[0], g.n[2]);
                check("Top", BC.Top, g.n[0], g.n[2]);
            }
            if (g.rank > 2)
            {
                check("Back", BC.Back, g.n[0], g.n[1]);
                check("Front", BC.Front, g.n[0], g.n[1]);
            }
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
