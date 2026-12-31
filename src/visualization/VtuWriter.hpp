/**
 * @file VtuWriter.hpp
 * @brief VTK XML structured export (no VTK library dependency).
 *
 * @details
 * Writes ParaView-readable VTK XML for every geometry defined in
 * @ref CFVTool_global.h. Cartesian and axisymmetric \((r,z)\) grids are written
 * as a `RectilinearGrid` (`.vtr`); the genuinely curved coordinate systems
 * (`eRadial_2D`, `eCylindrical_3D`, `eSpherical_3D`) are mapped to physical
 * \((x,y,z)\) node coordinates and written as a `StructuredGrid` (`.vts`) so the
 * annulus / cylinder / sphere is rendered with its true shape.
 *
 * Both ASCII and raw binary (base64, `header_type="UInt64"`) encodings are
 * supported via @ref VtuFormat. Only interior cells are exported (ghost cells
 * are dropped) so the cell/point counts are VTK-correct.
 *
 * User guide: @ref visualization.
 *
 * @see exportVtu
 */

#ifndef CFVTOOL_VTU_WRITER_H
#define CFVTOOL_VTU_WRITER_H

#include "fields/FieldVariables.hpp"
#include <fstream>
#include <string>
#include <vector>

namespace CFVTool {

/**
 * @defgroup cfvtool_visualization Visualization
 * @brief Export cell fields to VTK XML for ParaView.
 * @{
 */

/** @brief Data encoding used inside `DataArray` elements. */
enum class VtuFormat
{
    Ascii, /**< Human-readable space-separated numbers. */
    Binary /**< Base64-encoded little-endian doubles (`header_type="UInt64"`). */
};

/**
 * @brief Returns true when the geometry needs curvilinear point mapping.
 *
 * True for @ref eRadial_2D, @ref eCylindrical_3D and @ref eSpherical_3D, whose
 * coordinates are angles/radii rather than Cartesian axes.
 */
bool isCurvilinear(const MeshStructure& mesh);

/**
 * @brief Streaming writer for VTK XML structured grids.
 *
 * Typical sequence: construct → `writeGrid` → `writeCellScalar` → `close`.
 * `writeGrid` automatically selects a rectilinear or structured grid from the
 * mesh @ref MeshStructure::Dimension tag.
 */
class VtuWriter
{
public:
    /**
     * @brief Open output file.
     * @param filename Destination path.
     * @param format ASCII (default) or binary encoding.
     */
    explicit VtuWriter(const std::string& filename, VtuFormat format = VtuFormat::Ascii);
    ~VtuWriter();

    /**
     * @brief Write the grid geometry, auto-selecting the VTK grid type.
     *
     * Dispatches to @ref writeStructuredGrid for curvilinear geometries and to
     * @ref writeRectilinearGrid otherwise.
     */
    void writeGrid(const MeshStructure& mesh);

    /**
     * @brief Write an axis-aligned `RectilinearGrid` from cell boundaries.
     * @param mesh Cartesian / axisymmetric structured grid.
     */
    void writeRectilinearGrid(const MeshStructure& mesh);

    /**
     * @brief Write a `StructuredGrid` with physical \((x,y,z)\) node points.
     * @param mesh Curvilinear grid (radial, cylindrical-3D or spherical-3D).
     */
    void writeStructuredGrid(const MeshStructure& mesh);

    /** @brief Append scalar cell data array from a `CellVariable` (interior cells). */
    void writeCellScalar(const std::string& name, const CellVariable& field);

    /**
     * @brief Append raw per-cell doubles already in VTK cell order.
     * @param name Array name.
     * @param values One value per interior cell (length must equal the cell count).
     */
    void writeCellScalarRaw(const std::string& name, const VectorXd& values);

    /** @brief Close the open `CellData`, `Piece` and grid elements. */
    void close();

private:
    void writeHeader(const char* gridType);
    void openCellData();
    void writeDataArray(const char* type, const std::string& name,
                        const std::vector<double>& values, int components);

    std::ofstream out_;
    VtuFormat     format_;

    enum class Kind
    {
        None,
        Rectilinear,
        Structured
    } kind_ = Kind::None;

    bool gridWritten_  = false;
    bool cellDataOpen_ = false;
    bool closed_       = false;
};

/**
 * @brief One-call export: grid geometry + a single scalar field.
 * @param mesh Structured grid (any geometry in @ref CFVTool_global.h).
 * @param field Cell-centered solution.
 * @param path Output file path (e.g. `"output/phi.vtu"`).
 * @param format ASCII (default) or binary encoding.
 */
void exportVtu(const MeshStructure& mesh,
               const CellVariable& field,
               const std::string&  path,
               VtuFormat           format = VtuFormat::Ascii);

/** @} */ // cfvtool_visualization

} // namespace CFVTool

#endif // CFVTOOL_VTU_WRITER_H
