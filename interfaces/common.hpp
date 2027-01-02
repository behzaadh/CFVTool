/**
 * @file common.hpp
 * @brief Code shared by the Python, MATLAB and Julia interfaces: meshes by geometry tag, and array shapes.
 */

#ifndef CFVTOOL_INTERFACES_COMMON_H
#define CFVTOOL_INTERFACES_COMMON_H

#include "cfvtool.h"
#include "internal/GridGeometry.hpp"

#include <cmath>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

namespace CFVTool
{
    namespace interfaces
    {

        using Eigen::Index;
        using Shape = std::vector<Index>;

        /** @brief Number of coordinate axes of a geometry such as `eRadial_2D`. */
        inline int rankOf(double dimension)
        {
            return internal::withMetric(dimension, [](auto metric)
                                        { return decltype(metric)::rank; });
        }

        /** @brief Call the constructor that belongs to \p dimension, with sizes and lengths or with faces. */
        template <typename... Args>
        MeshStructure createMeshOf(double dimension, Args &&...args)
        {
            constexpr std::size_t count = sizeof...(Args);
            if constexpr (std::is_constructible_v<createMesh1D, Args...>)
            {
                if (dimIs(dimension, eCartesian_1D))
                    return createMesh1D(args...).MS;
                if (dimIs(dimension, eCylindrical_1D))
                    return createMeshCylindrical1D(args...).MS;
                if (dimIs(dimension, eSpherical_1D))
                    return createMeshSpherical1D(args...).MS;
            }
            if constexpr (std::is_constructible_v<createMesh2D, Args...>)
            {
                if (dimIs(dimension, eCartesian_2D))
                    return createMesh2D(args...).MS;
                if (dimIs(dimension, eCylindrical_2D))
                    return createMeshCylindrical2D(args...).MS;
                if (dimIs(dimension, eRadial_2D))
                    return createMeshRadial2D(args...).MS;
            }
            if constexpr (std::is_constructible_v<createMesh3D, Args...>)
            {
                if (dimIs(dimension, eCartesian_3D))
                    return createMesh3D(args...).MS;
                if (dimIs(dimension, eCylindrical_3D))
                    return createMeshCylindrical3D(args...).MS;
                if (dimIs(dimension, eSpherical_3D))
                    return createMeshSpherical3D(args...).MS;
            }
            throw std::invalid_argument("createMesh: " + std::to_string(count) + " arguments do not fit this geometry");
        }

        /** @brief Mesh from the face positions along each axis. */
        inline MeshStructure meshFromFaces(double dimension, std::vector<VectorXd> faces)
        {
            if (static_cast<int>(faces.size()) != rankOf(dimension))
            {
                throw std::invalid_argument("createMesh: wrong number of arguments for this geometry");
            }
            for (const VectorXd &f : faces)
            {
                const Index n = f.size();
                if (n < 2 || !f.allFinite() || (f.tail(n - 1) - f.head(n - 1)).minCoeff() <= 0.0)
                {
                    throw std::invalid_argument("createMesh: face positions must be increasing, at least two per axis");
                }
            }
            switch (faces.size())
            {
            case 1:
                return createMeshOf(dimension, faces[0]);
            case 2:
                return createMeshOf(dimension, faces[0], faces[1]);
            default:
                return createMeshOf(dimension, faces[0], faces[1], faces[2]);
            }
        }

        /** @brief Mesh with equal cells. */
        inline MeshStructure uniformMesh(double dimension, const std::vector<double> &cells,
                                         const std::vector<double> &lengths)
        {
            std::vector<unsigned int> n;
            for (double c : cells)
            {
                if (!(c >= 1.0 && c <= 1e9) || c != std::floor(c))
                {
                    throw std::invalid_argument("createMesh: the number of cells must be a positive integer");
                }
                n.push_back(static_cast<unsigned int>(c));
            }
            for (double length : lengths)
            {
                if (!(length > 0.0) || !std::isfinite(length))
                {
                    throw std::invalid_argument("createMesh: lengths must be positive");
                }
            }
            if (static_cast<int>(n.size()) != rankOf(dimension) || n.size() != lengths.size())
            {
                throw std::invalid_argument("createMesh: wrong number of arguments for this geometry");
            }
            switch (n.size())
            {
            case 1:
                return createMeshOf(dimension, n[0], lengths[0]);
            case 2:
                return createMeshOf(dimension, n[0], n[1], lengths[0], lengths[1]);
            default:
                return createMeshOf(dimension, n[0], n[1], n[2], lengths[0], lengths[1], lengths[2]);
            }
        }

        /** @brief File name from Python, MATLAB or Julia, which use UTF-8 also on Windows. */
        inline std::filesystem::path toPath(const std::string &name) { return std::filesystem::u8path(name); }

        /** @name Array shapes
         * The library stores 3D fields as matrices. Users of Python, MATLAB and Julia see arrays with one
         * index per axis. The first index changes fastest in all of them, so only the shape differs.
         * @{ */
        inline Shape interiorShape(const MeshStructure &mesh)
        {
            return Shape(mesh.Dims.data(), mesh.Dims.data() + rankOf(mesh.Dimension));
        }

        /** @brief Shape of `CellVariable::Value`, with one ghost cell on each side. */
        inline Shape cellShape(const MeshStructure &mesh)
        {
            Shape shape = interiorShape(mesh);
            for (Index &n : shape)
                n += 2;
            return shape;
        }

        /** @brief Shape of the values on the faces that are normal to \p axis. Empty if the mesh has no such axis. */
        inline Shape faceShape(const MeshStructure &mesh, int axis)
        {
            Shape shape = interiorShape(mesh);
            if (axis >= static_cast<int>(shape.size()))
                return {0};
            ++shape[axis];
            return shape;
        }
        /** @} */

    } // namespace interfaces
} // namespace CFVTool

#endif // CFVTOOL_INTERFACES_COMMON_H
