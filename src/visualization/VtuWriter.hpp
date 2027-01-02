/**
 * @file VtuWriter.hpp
 * @brief VTK XML export to `.vtu` files (no VTK library dependency).
 *
 * @details
 * Writes ParaView-readable VTK XML for every geometry defined in
 * @ref CFVTool_global.h. Each cell becomes a hexahedron of an
 * `UnstructuredGrid`, the grid type that the `.vtu` extension stands for. The
 * curved coordinate systems (`eRadial_2D`, `eCylindrical_3D`, `eSpherical_3D`)
 * are mapped to physical \f$(x,y,z)\f$ node coordinates so the annulus / cylinder /
 * sphere is rendered with its true shape.
 *
 * ASCII (the default) and binary (base64, `header_type="UInt64"`) encodings are
 * selected with @ref VtuFormat. Only interior cells are exported (ghost cells
 * are dropped) so the cell/point counts are VTK-correct.
 *
 * User guide: @ref visualization.
 *
 * @see exportVtu
 */

#ifndef CFVTOOL_VTU_WRITER_H
#define CFVTOOL_VTU_WRITER_H

#include "fields/FieldVariables.hpp"
#include <filesystem>
#include <fstream>
#include <string>

namespace CFVTool
{

    /**
     * @defgroup cfvtool_visualization Visualization
     * @brief Export cell fields to VTK XML for ParaView.
     * @{
     */

    /** @brief Data encoding used inside `DataArray` elements. */
    enum class VtuFormat
    {
        Ascii, /**< Human-readable numbers with 10 significant digits (default). */
        Binary /**< Base64-encoded values in full double precision. */
    };

    /**
     * @brief Returns true when the geometry needs curvilinear point mapping.
     *
     * True for @ref eRadial_2D, @ref eCylindrical_3D and @ref eSpherical_3D, whose
     * coordinates are angles/radii rather than Cartesian axes.
     */
    bool isCurvilinear(const MeshStructure &mesh);

    /**
     * @brief Streaming writer for VTK XML unstructured grids.
     *
     * Typical sequence: construct → `writeGrid` → `writeCellScalar` → `close`.
     * Call `writeCellScalar` once for each field.
     */
    class VtuWriter
    {
    public:
        /**
         * @brief Open output file. Throws `std::runtime_error` if this fails, for example because the
         *        folder does not exist.
         * @param filename Destination path.
         * @param format ASCII (default) or binary encoding.
         */
        explicit VtuWriter(const std::filesystem::path &filename, VtuFormat format = VtuFormat::Ascii);
        ~VtuWriter();

        /**
         * @brief Write the nodes and the hexahedral cells of any mesh geometry.
         *
         * Directions that the mesh does not have get unit thickness.
         */
        void writeGrid(const MeshStructure &mesh);

        /** @brief Append scalar cell data array from a `CellVariable` (interior cells). */
        void writeCellScalar(const std::string &name, const CellVariable &field);

        /**
         * @brief Append raw per-cell doubles already in VTK cell order.
         * @param name Array name.
         * @param values One value per interior cell (length must equal the cell count).
         */
        void writeCellScalarRaw(const std::string &name, const VectorXd &values);

        /** @brief Close the open `CellData`, `Piece` and grid elements. */
        void close();

    private:
        void openCellData();

        std::ofstream out_;
        VtuFormat format_;

        bool gridWritten_ = false;
        bool cellDataOpen_ = false;
        bool closed_ = false;
    };

    /**
     * @brief One-call export: grid geometry + a single scalar field.
     * @param mesh Structured grid (any geometry in @ref CFVTool_global.h).
     * @param field Cell-centered solution.
     * @param path Output file path (e.g. `"output/phi.vtu"`). Throws `std::runtime_error` if the folder
     *             does not exist or the file cannot be written.
     * @param format ASCII (default) or binary encoding.
     */
    void exportVtu(const MeshStructure &mesh,
                   const CellVariable &field,
                   const std::filesystem::path &path,
                   VtuFormat format = VtuFormat::Ascii);

    /** @} */ // cfvtool_visualization

} // namespace CFVTool

#endif // CFVTOOL_VTU_WRITER_H
