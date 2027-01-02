/**
 * @file VtuWriter.cpp
 * @brief VTK XML unstructured-grid writer (no VTK dependency).
 *
 * @details
 * Exports interior cells of any @ref CFVTool_global.h geometry as an
 * `UnstructuredGrid` of hexahedra, the grid type that ParaView expects in a
 * `.vtu` file. Radial, cylindrical-3D and spherical-3D grids are mapped to
 * physical Cartesian node coordinates. ASCII or base64 binary encoding is
 * selected at construction time.
 *
 * Chapter: @ref visualization.
 */

#include "visualization/VtuWriter.hpp"
#include "CFVTool_global.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <stdexcept>
#include <system_error>

namespace CFVTool
{

    namespace
    {

        /** @brief Base64-encode a raw byte buffer (RFC 4648, with padding). */
        std::string base64Encode(const unsigned char *data, std::size_t len)
        {
            static const char tbl[] =
                "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
            std::string out;
            out.reserve(((len + 2) / 3) * 4);

            std::size_t i = 0;
            for (; i + 2 < len; i += 3)
            {
                const unsigned int n =
                    (static_cast<unsigned int>(data[i]) << 16) |
                    (static_cast<unsigned int>(data[i + 1]) << 8) |
                    static_cast<unsigned int>(data[i + 2]);
                out.push_back(tbl[(n >> 18) & 0x3F]);
                out.push_back(tbl[(n >> 12) & 0x3F]);
                out.push_back(tbl[(n >> 6) & 0x3F]);
                out.push_back(tbl[n & 0x3F]);
            }
            if (i < len)
            {
                unsigned int n = static_cast<unsigned int>(data[i]) << 16;
                const bool two = (i + 1 < len);
                if (two)
                {
                    n |= static_cast<unsigned int>(data[i + 1]) << 8;
                }
                out.push_back(tbl[(n >> 18) & 0x3F]);
                out.push_back(tbl[(n >> 12) & 0x3F]);
                out.push_back(two ? tbl[(n >> 6) & 0x3F] : '=');
                out.push_back('=');
            }
            return out;
        }

        /**
         * @brief Node (cell-boundary) coordinates along one direction.
         *
         * Uses the @ref FaceCenters positions when available (`N+1` boundaries for `N`
         * cells). Degenerate directions (a single nominal cell) get a unit-thickness
         * pair so VTK sees exactly one cell.
         */
        VectorXd axisNodes(const VectorXd &faces, int nCells)
        {
            if (static_cast<int>(faces.size()) == nCells + 1)
            {
                return faces;
            }
            VectorXd nodes(2);
            const double base = (faces.size() > 0) ? faces(0) : 0.0;
            nodes << base, base + 1.0;
            return nodes;
        }

        /** @brief Write one `DataArray` element; `type` is the VTK name of `T`. */
        template <typename T>
        void writeDataArray(std::ostream &out,
                            VtuFormat format,
                            const char *type,
                            const std::string &name,
                            const std::vector<T> &values,
                            int components = 1)
        {
            out << "        <DataArray type=\"" << type << "\" Name=\"" << name
                << "\" NumberOfComponents=\"" << components << "\" format=\""
                << (format == VtuFormat::Binary ? "binary" : "ascii") << "\">\n          ";

            if (format == VtuFormat::Ascii)
            {
                out << std::setprecision(10);
                for (const T &v : values)
                {
                    out << +v << ' '; // unary plus prints 8-bit integers as numbers
                }
            }
            else
            {
                const std::uint64_t nBytes = static_cast<std::uint64_t>(values.size()) * sizeof(T);
                std::vector<unsigned char> buf(sizeof(std::uint64_t) + nBytes);
                std::memcpy(buf.data(), &nBytes, sizeof(std::uint64_t));
                if (nBytes > 0)
                {
                    std::memcpy(buf.data() + sizeof(std::uint64_t), values.data(), nBytes);
                }
                out << base64Encode(buf.data(), buf.size());
            }
            out << "\n        </DataArray>\n";
        }

    } // namespace

    bool isCurvilinear(const MeshStructure &mesh)
    {
        const double d = mesh.Dimension;
        return d == eRadial_2D || d == eCylindrical_3D || d == eSpherical_3D;
    }

    VtuWriter::VtuWriter(const std::filesystem::path &filename, VtuFormat format)
        : out_(filename), format_(format)
    {
        if (!out_)
        {
            const std::filesystem::path folder = filename.parent_path();
            std::error_code ignored;
            const bool missing = !folder.empty() && !std::filesystem::is_directory(folder, ignored);
            throw std::runtime_error("VtuWriter: cannot write \"" + filename.u8string() + "\"" +
                                     (missing ? ": the folder \"" + folder.u8string() + "\" does not exist" : ""));
        }
        out_ << "<?xml version=\"1.0\"?>\n";
    }

    VtuWriter::~VtuWriter()
    {
        if (!closed_)
        {
            close();
        }
    }

    void VtuWriter::writeGrid(const MeshStructure &mesh)
    {
        // Node coordinates along the three mesh axes.
        const VectorXd a = axisNodes(mesh.Facecenters.X, mesh.Dims[0]);
        const VectorXd b = axisNodes(mesh.Facecenters.Y, mesh.Dims[1]);
        const VectorXd c = axisNodes(mesh.Facecenters.Z, mesh.Dims[2]);

        const std::int64_t ni = a.size();
        const std::int64_t nj = b.size();
        const std::int64_t nk = c.size();

        const double dim = mesh.Dimension;

        // Map node (i, j, k) to physical (x, y, z).
        auto point = [&](std::int64_t i, std::int64_t j, std::int64_t k) -> std::array<double, 3>
        {
            if (dim == eRadial_2D || dim == eCylindrical_3D)
            { // r, theta, z
                return {a(i) * std::cos(b(j)), a(i) * std::sin(b(j)), c(k)};
            }
            if (dim == eSpherical_3D)
            { // r, theta (polar), phi (azimuth)
                return {a(i) * std::sin(b(j)) * std::cos(c(k)),
                        a(i) * std::sin(b(j)) * std::sin(c(k)),
                        a(i) * std::cos(b(j))};
            }
            return {a(i), b(j), c(k)};
        };

        std::vector<double> points;
        points.reserve(static_cast<std::size_t>(3 * ni * nj * nk));
        for (std::int64_t k = 0; k < nk; ++k)
        {
            for (std::int64_t j = 0; j < nj; ++j)
            {
                for (std::int64_t i = 0; i < ni; ++i)
                {
                    const std::array<double, 3> p = point(i, j, k);
                    points.insert(points.end(), p.begin(), p.end());
                }
            }
        }

        // One hexahedron per cell, in the same order as interiorValues().
        const std::size_t nCells = static_cast<std::size_t>((ni - 1) * (nj - 1) * (nk - 1));
        std::vector<std::int64_t> connectivity;
        std::vector<std::int64_t> offsets;
        connectivity.reserve(8 * nCells);
        offsets.reserve(nCells);
        for (std::int64_t k = 0; k + 1 < nk; ++k)
        {
            for (std::int64_t j = 0; j + 1 < nj; ++j)
            {
                for (std::int64_t i = 0; i + 1 < ni; ++i)
                {
                    const std::int64_t n = i + ni * (j + nj * k);
                    const std::int64_t top = n + ni * nj;
                    connectivity.insert(connectivity.end(),
                                        {n, n + 1, n + 1 + ni, n + ni,
                                         top, top + 1, top + 1 + ni, top + ni});
                    offsets.push_back(static_cast<std::int64_t>(connectivity.size()));
                }
            }
        }
        const std::vector<std::uint8_t> types(nCells, 12); // VTK_HEXAHEDRON

        out_ << "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" "
                "header_type=\"UInt64\">\n"
             << "  <UnstructuredGrid>\n"
             << "    <Piece NumberOfPoints=\"" << ni * nj * nk << "\" NumberOfCells=\"" << nCells
             << "\">\n"
             << "      <Points>\n";
        writeDataArray(out_, format_, "Float64", "Points", points, 3);
        out_ << "      </Points>\n"
             << "      <Cells>\n";
        writeDataArray(out_, format_, "Int64", "connectivity", connectivity);
        writeDataArray(out_, format_, "Int64", "offsets", offsets);
        writeDataArray(out_, format_, "UInt8", "types", types);
        out_ << "      </Cells>\n";

        gridWritten_ = true;
        openCellData();
    }

    void VtuWriter::openCellData()
    {
        if (!cellDataOpen_)
        {
            out_ << "      <CellData>\n";
            cellDataOpen_ = true;
        }
    }

    void VtuWriter::writeCellScalar(const std::string &name, const CellVariable &field)
    {
        if (!gridWritten_)
        {
            writeGrid(field.Domain);
        }
        const MatrixXd interior = interiorValues(field);
        writeCellScalarRaw(name, VectorXd::Map(interior.data(), interior.size()));
    }

    void VtuWriter::writeCellScalarRaw(const std::string &name, const VectorXd &values)
    {
        openCellData();
        writeDataArray(out_, format_, "Float64", name,
                       std::vector<double>(values.data(), values.data() + values.size()));
    }

    void VtuWriter::close()
    {
        if (closed_)
        {
            return;
        }
        if (gridWritten_)
        {
            if (cellDataOpen_)
            {
                out_ << "      </CellData>\n";
            }
            out_ << "    </Piece>\n"
                 << "  </UnstructuredGrid>\n";
        }
        out_ << "</VTKFile>\n";
        out_.close();
        closed_ = true;
    }

    void exportVtu(const MeshStructure &mesh,
                   const CellVariable &field,
                   const std::filesystem::path &path,
                   VtuFormat format)
    {
        VtuWriter writer(path, format);
        writer.writeGrid(mesh);
        writer.writeCellScalar("phi", field);
        writer.close();
    }

} // namespace CFVTool
