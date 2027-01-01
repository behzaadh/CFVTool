/**
 * @file CFVTool_global.h
 * @brief Global dimension tags and geometry dispatch helpers for CFVTool.
 *
 * @details
 * Every `MeshStructure` carries a `Dimension` field set to one of the constants
 * below. Discretization and boundary routines use `dimIs()` to route to the
 * correct stencil (Cartesian vs cylindrical metric factors, etc.).
 *
 * Full geometry table: @ref mesh_types.
 *
 * @see cfvtool_mesh, cfvtool_discretization, cfvtool_boundary
 */

#ifndef CFVTOOL_GLOBAL_H
#define CFVTOOL_GLOBAL_H

#include <cmath>
#include <limits>

namespace CFVTool
{

    /**
     * @defgroup cfvtool_core Core constants
     * @brief Geometry tags and floating-point comparison utilities.
     * @{
     */

    /** @brief 1D Cartesian line mesh (\f$x\f$). */
    constexpr double eCartesian_1D = 1.0;
    /** @brief 1D axisymmetric cylindrical coordinate (\f$r\f$). */
    constexpr double eCylindrical_1D = 1.5;
    /** @brief 1D spherical radial coordinate (\f$r\f$). */
    constexpr double eSpherical_1D = 1.8;
    /** @brief 2D Cartesian plane (\f$x,y\f$). */
    constexpr double eCartesian_2D = 2.0;
    /** @brief 2D axisymmetric \f$(r,z)\f$. */
    constexpr double eCylindrical_2D = 2.5;
    /** @brief 2D polar \f$(r,\theta)\f$. */
    constexpr double eRadial_2D = 2.8;
    /** @brief 3D Cartesian box (\f$x,y,z\f$). */
    constexpr double eCartesian_3D = 3.0;
    /** @brief 3D cylindrical \f$(r,\theta,z)\f$. */
    constexpr double eCylindrical_3D = 3.2;
    /** @brief 3D spherical \f$(r,\theta,\phi)\f$. */
    constexpr double eSpherical_3D = 3.5;

    /**
     * @brief Exact floating-point equality (machine epsilon).
     * @param X First value.
     * @param Y Second value.
     * @return True if \f$|X-Y| < \epsilon\f$.
     */
    inline bool AreSame(double X, double Y)
    {
        return std::fabs(X - Y) < std::numeric_limits<double>::epsilon();
    }

    /**
     * @brief Test whether a mesh dimension tag equals a geometry constant.
     * @param d Value from `MeshStructure::Dimension`.
     * @param tag One of `eCartesian_1D`, `eCartesian_2D`, …
     */
    inline bool dimIs(double d, double tag)
    {
        return AreSame(d, tag);
    }

    /** @} */ // cfvtool_core

} // namespace CFVTool

#endif // CFVTOOL_GLOBAL_H
