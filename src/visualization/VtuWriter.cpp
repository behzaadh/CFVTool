/**
 * @file VtuWriter.cpp
 * @brief VTK XML structured-grid writer (no VTK dependency).
 *
 * @details
 * Exports interior cells of any @ref CFVTool_global.h geometry. Cartesian and
 * axisymmetric \((r,z)\) grids become a `RectilinearGrid`; radial, cylindrical-3D
 * and spherical-3D grids are mapped to physical Cartesian node coordinates and
 * written as a `StructuredGrid`. ASCII or base64 binary encoding is selected at
 * construction time.
 *
 * Chapter: @ref visualization.
 */

#include "visualization/VtuWriter.hpp"
#include "CFVTool_global.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>

namespace CFVTool {

namespace {

/** @brief Base64-encode a raw byte buffer (RFC 4648, with padding). */
std::string base64Encode(const unsigned char* data, std::size_t len)
{
    static const char tbl[] =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    std::string out;
    out.reserve(((len + 2) / 3) * 4);

    std::size_t i = 0;
    for (; i + 2 < len; i += 3) {
        const unsigned int n =
            (static_cast<unsigned int>(data[i]) << 16) |
            (static_cast<unsigned int>(data[i + 1]) << 8) |
            static_cast<unsigned int>(data[i + 2]);
        out.push_back(tbl[(n >> 18) & 0x3F]);
        out.push_back(tbl[(n >> 12) & 0x3F]);
        out.push_back(tbl[(n >> 6) & 0x3F]);
        out.push_back(tbl[n & 0x3F]);
    }
    if (i < len) {
        unsigned int n = static_cast<unsigned int>(data[i]) << 16;
        const bool   two = (i + 1 < len);
        if (two) {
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
VectorXd axisNodes(const VectorXd& faces, int nCells)
{
    if (static_cast<int>(faces.size()) == nCells + 1) {
        return faces;
    }
    VectorXd nodes(2);
    const double base = (faces.size() > 0) ? faces(0) : 0.0;
    nodes << base, base + 1.0;
    return nodes;
}

} // namespace

bool isCurvilinear(const MeshStructure& mesh)
{
    const double d = mesh.Dimension;
    return d == eRadial_2D || d == eCylindrical_3D || d == eSpherical_3D;
}

VtuWriter::VtuWriter(const std::string& filename, VtuFormat format)
    : out_(filename), format_(format)
{
    out_ << "<?xml version=\"1.0\"?>\n";
}

VtuWriter::~VtuWriter()
{
    if (!closed_) {
        close();
    }
}

void VtuWriter::writeHeader(const char* gridType)
{
    out_ << "<VTKFile type=\"" << gridType
         << "\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n";
}

void VtuWriter::writeDataArray(const char*                type,
                               const std::string&         name,
                               const std::vector<double>& values,
                               int                        components)
{
    out_ << "        <DataArray type=\"" << type << "\" Name=\"" << name
         << "\" NumberOfComponents=\"" << components << "\" format=\""
         << (format_ == VtuFormat::Binary ? "binary" : "ascii") << "\">\n";

    if (format_ == VtuFormat::Ascii) {
        out_ << "          " << std::setprecision(10);
        for (double v : values) {
            out_ << v << ' ';
        }
        out_ << '\n';
    } else {
        const std::uint64_t nBytes = static_cast<std::uint64_t>(values.size()) * sizeof(double);
        std::vector<unsigned char> buf(sizeof(std::uint64_t) + nBytes);
        std::memcpy(buf.data(), &nBytes, sizeof(std::uint64_t));
        if (nBytes > 0) {
            std::memcpy(buf.data() + sizeof(std::uint64_t), values.data(), nBytes);
        }
        out_ << "          " << base64Encode(buf.data(), buf.size()) << '\n';
    }
    out_ << "        </DataArray>\n";
}

void VtuWriter::writeGrid(const MeshStructure& mesh)
{
    if (isCurvilinear(mesh)) {
        writeStructuredGrid(mesh);
    } else {
        writeRectilinearGrid(mesh);
    }
}

void VtuWriter::writeRectilinearGrid(const MeshStructure& mesh)
{
    const int Nx = mesh.Dims[0];
    const int Ny = mesh.Dims[1];
    const int Nz = mesh.Dims[2];

    const VectorXd xc = axisNodes(mesh.Facecenters.X, Nx);
    const VectorXd yc = axisNodes(mesh.Facecenters.Y, Ny);
    const VectorXd zc = axisNodes(mesh.Facecenters.Z, Nz);

    const int ex = static_cast<int>(xc.size()) - 1;
    const int ey = static_cast<int>(yc.size()) - 1;
    const int ez = static_cast<int>(zc.size()) - 1;

    writeHeader("RectilinearGrid");
    out_ << "  <RectilinearGrid WholeExtent=\"0 " << ex << " 0 " << ey << " 0 " << ez << "\">\n";
    out_ << "    <Piece Extent=\"0 " << ex << " 0 " << ey << " 0 " << ez << "\">\n";
    out_ << "      <Coordinates>\n";

    auto coord = [&](const char* tag, const VectorXd& c) {
        writeDataArray("Float64", tag, std::vector<double>(c.data(), c.data() + c.size()), 1);
    };
    coord("XCoordinates", xc);
    coord("YCoordinates", yc);
    coord("ZCoordinates", zc);

    out_ << "      </Coordinates>\n";
    kind_        = Kind::Rectilinear;
    gridWritten_ = true;
    openCellData();
}

void VtuWriter::writeStructuredGrid(const MeshStructure& mesh)
{
    const int Nx = mesh.Dims[0];
    const int Ny = mesh.Dims[1];
    const int Nz = mesh.Dims[2];

    const VectorXd rc = axisNodes(mesh.Facecenters.X, Nx);
    const VectorXd ac = axisNodes(mesh.Facecenters.Y, Ny); // angle (theta) or axial
    const VectorXd bc = axisNodes(mesh.Facecenters.Z, Nz); // theta (cyl) or phi (sph)

    const int ni = static_cast<int>(rc.size());
    const int nj = static_cast<int>(ac.size());
    const int nk = static_cast<int>(bc.size());

    const double dim = mesh.Dimension;

    // Map (node i,j,k) -> physical (x,y,z) for the active geometry.
    auto point = [&](int i, int j, int k) -> std::array<double, 3> {
        const double r = rc(i);
        if (dim == eRadial_2D) {
            const double theta = ac(j);
            return {r * std::cos(theta), r * std::sin(theta), 0.0};
        }
        if (dim == eCylindrical_3D) {
            const double axial = ac(j);
            const double theta = bc(k);
            return {r * std::cos(theta), r * std::sin(theta), axial};
        }
        // eSpherical_3D: r, theta (polar), phi (azimuth)
        const double theta = ac(j);
        const double phi   = bc(k);
        return {r * std::sin(theta) * std::cos(phi),
                r * std::sin(theta) * std::sin(phi),
                r * std::cos(theta)};
    };

    writeHeader("StructuredGrid");
    out_ << "  <StructuredGrid WholeExtent=\"0 " << ni - 1 << " 0 " << nj - 1 << " 0 " << nk - 1
         << "\">\n";
    out_ << "    <Piece Extent=\"0 " << ni - 1 << " 0 " << nj - 1 << " 0 " << nk - 1 << "\">\n";
    out_ << "      <Points>\n";

    std::vector<double> pts;
    pts.reserve(static_cast<std::size_t>(ni) * nj * nk * 3);
    for (int k = 0; k < nk; ++k) {
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                const std::array<double, 3> p = point(i, j, k);
                pts.push_back(p[0]);
                pts.push_back(p[1]);
                pts.push_back(p[2]);
            }
        }
    }
    writeDataArray("Float64", "Points", pts, 3);

    out_ << "      </Points>\n";
    kind_        = Kind::Structured;
    gridWritten_ = true;
    openCellData();
}

void VtuWriter::openCellData()
{
    if (!cellDataOpen_) {
        out_ << "      <CellData>\n";
        cellDataOpen_ = true;
    }
}

void VtuWriter::writeCellScalar(const std::string& name, const CellVariable& field)
{
    if (!gridWritten_) {
        writeGrid(field.Domain);
    }
    const MatrixXd interior = interiorValues(field);
    writeCellScalarRaw(name, VectorXd::Map(interior.data(), interior.size()));
}

void VtuWriter::writeCellScalarRaw(const std::string& name, const VectorXd& values)
{
    openCellData();
    writeDataArray("Float64", name,
                   std::vector<double>(values.data(), values.data() + values.size()), 1);
}

void VtuWriter::close()
{
    if (closed_) {
        return;
    }
    if (gridWritten_) {
        if (cellDataOpen_) {
            out_ << "      </CellData>\n";
        }
        out_ << "    </Piece>\n";
        out_ << (kind_ == Kind::Structured ? "  </StructuredGrid>\n" : "  </RectilinearGrid>\n");
    }
    out_ << "</VTKFile>\n";
    out_.close();
    closed_ = true;
}

void exportVtu(const MeshStructure& mesh,
               const CellVariable& field,
               const std::string&  path,
               VtuFormat           format)
{
    VtuWriter writer(path, format);
    writer.writeGrid(mesh);
    writer.writeCellScalar("phi", field);
    writer.close();
}

} // namespace CFVTool
