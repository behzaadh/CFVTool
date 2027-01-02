#include <gtest/gtest.h>
#include "test_helpers.hpp"
#include "visualization/VtuWriter.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace CFVTool;

namespace
{

    std::string readFile(const std::string &path)
    {
        std::ifstream in(path, std::ios::binary);
        std::ostringstream ss;
        ss << in.rdbuf();
        return ss.str();
    }

    std::vector<unsigned char> base64Decode(const std::string &s)
    {
        auto val = [](char c) -> int
        {
            if (c >= 'A' && c <= 'Z')
                return c - 'A';
            if (c >= 'a' && c <= 'z')
                return c - 'a' + 26;
            if (c >= '0' && c <= '9')
                return c - '0' + 52;
            if (c == '+')
                return 62;
            if (c == '/')
                return 63;
            return -1;
        };
        std::vector<unsigned char> out;
        int buf = 0, bits = 0;
        for (char c : s)
        {
            const int v = val(c);
            if (v < 0)
                continue; // skip '=', whitespace
            buf = (buf << 6) | v;
            bits += 6;
            if (bits >= 8)
            {
                bits -= 8;
                out.push_back(static_cast<unsigned char>((buf >> bits) & 0xFF));
            }
        }
        return out;
    }

    /** The values of a named `DataArray`, for either encoding. */
    template <typename T>
    std::vector<double> readArray(const std::string &txt, const std::string &name)
    {
        const auto at = txt.find("Name=\"" + name + "\"");
        if (at == std::string::npos)
        {
            ADD_FAILURE() << "no array " << name;
            return {};
        }
        const auto open = txt.find('>', at);
        const std::string tag = txt.substr(at, open - at);
        const std::string payload = txt.substr(open + 1, txt.find("</DataArray>", open) - open - 1);

        std::vector<double> values;
        if (tag.find("format=\"ascii\"") != std::string::npos)
        {
            std::istringstream in(payload);
            for (double v; in >> v;)
            {
                values.push_back(v);
            }
            return values;
        }

        const std::vector<unsigned char> bytes = base64Decode(payload);
        std::uint64_t nBytes = 0;
        if (bytes.size() < sizeof(nBytes))
        {
            ADD_FAILURE() << "no header in " << name;
            return {};
        }
        std::memcpy(&nBytes, bytes.data(), sizeof(nBytes));
        EXPECT_EQ(bytes.size(), sizeof(nBytes) + nBytes);
        for (std::size_t i = sizeof(nBytes); i + sizeof(T) <= bytes.size(); i += sizeof(T))
        {
            T v;
            std::memcpy(&v, bytes.data() + i, sizeof(T));
            values.push_back(static_cast<double>(v));
        }
        return values;
    }

    using Vec3 = Eigen::Vector3d;

} // namespace

TEST(VtuWriter, GeometryClassification)
{
    EXPECT_FALSE(isCurvilinear(createMesh1D(4, 1.0).MS));
    EXPECT_FALSE(isCurvilinear(createMesh2D(4, 4, 1.0, 1.0).MS));
    EXPECT_FALSE(isCurvilinear(createMeshCylindrical2D(4, 4, 1.0, 1.0).MS));
    EXPECT_TRUE(isCurvilinear(createMeshRadial2D(4, 8, 1.0, 6.28).MS));
    EXPECT_TRUE(isCurvilinear(createMeshCylindrical3D(4, 4, 8, 1.0, 1.0, 6.28).MS));
    EXPECT_TRUE(isCurvilinear(createMeshSpherical3D(4, 8, 8, 1.0, 3.14, 6.28).MS));
}

TEST(VtuWriter, AsciiIsTheDefaultAndBinaryIsOptional)
{
    const auto m = createMesh2D(5, 4, 1.0, 1.0);
    const auto c = createCellVariable(m.MS, 1.0);
    exportVtu(m.MS, c, "vtu_default.vtu");
    exportVtu(m.MS, c, "vtu_ascii.vtu", VtuFormat::Ascii);
    exportVtu(m.MS, c, "vtu_binary.vtu", VtuFormat::Binary);

    const std::string ascii = readFile("vtu_default.vtu");
    EXPECT_NE(ascii.find("format=\"ascii\""), std::string::npos);
    EXPECT_EQ(ascii.find("format=\"binary\""), std::string::npos);
    EXPECT_EQ(ascii, readFile("vtu_ascii.vtu"));

    const std::string binary = readFile("vtu_binary.vtu");
    EXPECT_NE(binary.find("format=\"binary\""), std::string::npos);
    EXPECT_EQ(binary.find("format=\"ascii\""), std::string::npos);
}

// ParaView picks the reader from the extension: a .vtu file must hold an UnstructuredGrid.
// Every cell must be a right-handed hexahedron around its own cell centre, in both encodings.
TEST(VtuWriter, EveryGeometryIsAnUnstructuredGridOfValidCells)
{
    for (const auto &[name, mesh] : allMeshes())
    {
        for (const VtuFormat format : {VtuFormat::Ascii, VtuFormat::Binary})
        {
            SCOPED_TRACE(name);
            const int nx = mesh.Dims[0], ny = mesh.Dims[1], nz = mesh.Dims[2];
            const std::size_t nCells = static_cast<std::size_t>(nx) * ny * nz;

            VectorXd index(nCells);
            for (std::size_t n = 0; n < nCells; ++n)
            {
                index(n) = static_cast<double>(n) + 0.25;
            }
            {
                VtuWriter writer("vtu_geometry.vtu", format);
                writer.writeGrid(mesh);
                writer.writeCellScalarRaw("index", index);
                writer.writeCellScalar("phi", createCellVariable(mesh, 0.0));
            }

            const std::string txt = readFile("vtu_geometry.vtu");
            EXPECT_NE(txt.find("<VTKFile type=\"UnstructuredGrid\""), std::string::npos);
            EXPECT_NE(txt.find("NumberOfCells=\"" + std::to_string(nCells) + "\""),
                      std::string::npos);

            const auto points = readArray<double>(txt, "Points");
            const auto nodes = readArray<std::int64_t>(txt, "connectivity");
            const auto offsets = readArray<std::int64_t>(txt, "offsets");
            const auto types = readArray<std::uint8_t>(txt, "types");
            const auto values = readArray<double>(txt, "index");
            ASSERT_EQ(nodes.size(), 8 * nCells);
            ASSERT_EQ(offsets.size(), nCells);
            ASSERT_EQ(types.size(), nCells);
            ASSERT_EQ(values.size(), nCells);
            EXPECT_EQ(readArray<double>(txt, "phi").size(), nCells);

            for (std::size_t n = 0; n < nCells; ++n)
            {
                EXPECT_EQ(offsets[n], 8.0 * (n + 1));
                EXPECT_EQ(types[n], 12.0);
                EXPECT_EQ(values[n], n + 0.25);

                std::vector<Vec3> p;
                for (int v = 0; v < 8; ++v)
                {
                    const auto at = static_cast<std::size_t>(nodes[8 * n + v]);
                    ASSERT_LT(3 * at + 2, points.size());
                    p.emplace_back(points[3 * at], points[3 * at + 1], points[3 * at + 2]);
                }
                // Mean edge in each direction; VTK lists the corners of the lower face, then
                // those of the upper face, both counter-clockwise.
                const Vec3 e1 = (p[1] + p[2] + p[5] + p[6] - p[0] - p[3] - p[4] - p[7]) / 4;
                const Vec3 e2 = (p[2] + p[3] + p[6] + p[7] - p[0] - p[1] - p[4] - p[5]) / 4;
                const Vec3 e3 = (p[4] + p[5] + p[6] + p[7] - p[0] - p[1] - p[2] - p[3]) / 4;
                EXPECT_GT(e1.cross(e2).dot(e3), 0.0) << "cell " << n;
            }
        }
    }
}

// The order of the cells has to match the order of the exported values.
TEST(VtuWriter, ValuesBelongToTheirCells)
{
    const auto m = createMesh3D(4, 3, 2, 1.0, 2.0, 3.0);
    CellVariable c = createCellVariable(m.MS, 0.0);
    const int nx = 4, ny = 3, nz = 2;

    // phi = x + 10 y + 100 z at the cell centres.
    for (int k = 0; k < nz; ++k)
    {
        for (int j = 0; j < ny; ++j)
        {
            for (int i = 0; i < nx; ++i)
            {
                c.Value.data()[(i + 1) + (nx + 2) * ((j + 1) + (ny + 2) * (k + 1))] =
                    m.MS.Cellcenters.X(i) + 10 * m.MS.Cellcenters.Y(j) +
                    100 * m.MS.Cellcenters.Z(k);
            }
        }
    }
    exportVtu(m.MS, c, "vtu_order.vtu", VtuFormat::Binary);

    const std::string txt = readFile("vtu_order.vtu");
    const auto points = readArray<double>(txt, "Points");
    const auto nodes = readArray<std::int64_t>(txt, "connectivity");
    const auto phi = readArray<double>(txt, "phi");
    ASSERT_EQ(phi.size(), static_cast<std::size_t>(nx * ny * nz));
    for (std::size_t n = 0; n < phi.size(); ++n)
    {
        Vec3 centre = Vec3::Zero();
        for (int v = 0; v < 8; ++v)
        {
            const auto at = static_cast<std::size_t>(nodes[8 * n + v]);
            centre += Vec3(points[3 * at], points[3 * at + 1], points[3 * at + 2]) / 8;
        }
        EXPECT_NEAR(phi[n], centre.dot(Vec3(1, 10, 100)), 1e-10) << "cell " << n;
    }
}

// Cylindrical 3D axes are (r, theta, z): the node at r=1, theta=0, z=5 is (1, 0, 5).
TEST(VtuWriter, Cylindrical3DMapsSecondAxisToAngle)
{
    auto m = createMeshCylindrical3D(1, 2, 1, 1.0, 1.0, 5.0);
    exportVtu(m.MS, createCellVariable(m.MS, 1.0), "vtu_cylindrical3d.vtu");
    EXPECT_NE(readFile("vtu_cylindrical3d.vtu").find(" 1 0 5 "), std::string::npos);
}

TEST(VtuWriter, MissingFolderIsAnError)
{
    const auto m = createMesh1D(3, 1.0);
    const auto c = createCellVariable(m.MS, 1.0);
    try
    {
        exportVtu(m.MS, c, "no_such_folder/phi.vtu");
        FAIL() << "no exception";
    }
    catch (const std::runtime_error &e)
    {
        EXPECT_NE(std::string(e.what()).find("\"no_such_folder\" does not exist"), std::string::npos) << e.what();
    }
    EXPECT_THROW(VtuWriter("."), std::runtime_error); // a folder is not a file
}
