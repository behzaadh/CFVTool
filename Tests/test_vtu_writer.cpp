#include <gtest/gtest.h>
#include "cfvtool.h"
#include "visualization/VtuWriter.hpp"

#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace CFVTool;

namespace {

std::string readFile(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

std::vector<unsigned char> base64Decode(const std::string& s)
{
    auto val = [](char c) -> int {
        if (c >= 'A' && c <= 'Z') return c - 'A';
        if (c >= 'a' && c <= 'z') return c - 'a' + 26;
        if (c >= '0' && c <= '9') return c - '0' + 52;
        if (c == '+') return 62;
        if (c == '/') return 63;
        return -1;
    };
    std::vector<unsigned char> out;
    int buf = 0, bits = 0;
    for (char c : s) {
        const int v = val(c);
        if (v < 0) continue; // skip '=', whitespace
        buf = (buf << 6) | v;
        bits += 6;
        if (bits >= 8) {
            bits -= 8;
            out.push_back(static_cast<unsigned char>((buf >> bits) & 0xFF));
        }
    }
    return out;
}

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

TEST(VtuWriter, CartesianWritesRectilinear)
{
    auto m = createMesh2D(5, 4, 1.0, 1.0);
    auto c = createCellVariable(m.MS, 1.0);
    exportVtu(m.MS, c, "vtu_cartesian.vtu");

    const std::string txt = readFile("vtu_cartesian.vtu");
    EXPECT_NE(txt.find("RectilinearGrid"), std::string::npos);
    EXPECT_NE(txt.find("format=\"ascii\""), std::string::npos);
    EXPECT_EQ(txt.find("StructuredGrid"), std::string::npos);
}

// Cylindrical 3D axes are (r, theta, z): the node at r=1, theta=0, z=5 is (1, 0, 5).
TEST(VtuWriter, Cylindrical3DMapsSecondAxisToAngle)
{
    auto m = createMeshCylindrical3D(1, 2, 1, 1.0, 1.0, 5.0);
    exportVtu(m.MS, createCellVariable(m.MS, 1.0), "vtu_cylindrical3d.vtu");
    EXPECT_NE(readFile("vtu_cylindrical3d.vtu").find(" 1 0 5 "), std::string::npos);
}

TEST(VtuWriter, RadialWritesStructuredPoints)
{
    auto m = createMeshRadial2D(6, 12, 1.0, 6.283185307179586);
    auto c = createCellVariable(m.MS, 2.0);
    exportVtu(m.MS, c, "vtu_radial.vtu");

    const std::string txt = readFile("vtu_radial.vtu");
    EXPECT_NE(txt.find("StructuredGrid"), std::string::npos);
    EXPECT_NE(txt.find("<Points>"), std::string::npos);
    EXPECT_NE(txt.find("NumberOfComponents=\"3\""), std::string::npos);
}

TEST(VtuWriter, BinaryRoundTripValues)
{
    auto m = createMesh1D(4, 1.0);
    auto c = createCellVariable(m.MS, 0.0);
    for (int i = 0; i < 4; ++i) {
        c.Value(i + 1, 0) = static_cast<double>(i) + 0.25;
    }

    exportVtu(m.MS, c, "vtu_binary.vtu", VtuFormat::Binary);
    const std::string txt = readFile("vtu_binary.vtu");
    ASSERT_NE(txt.find("format=\"binary\""), std::string::npos);

    // Locate the CellData "phi" array payload.
    const std::string key = "Name=\"phi\"";
    const auto        kp  = txt.find(key);
    ASSERT_NE(kp, std::string::npos);
    const auto open  = txt.find('>', kp);
    const auto close = txt.find("</DataArray>", open);
    ASSERT_NE(close, std::string::npos);
    std::string payload = txt.substr(open + 1, close - open - 1);

    const std::vector<unsigned char> bytes = base64Decode(payload);
    ASSERT_GE(bytes.size(), sizeof(std::uint64_t));

    std::uint64_t nBytes = 0;
    std::memcpy(&nBytes, bytes.data(), sizeof(std::uint64_t));
    ASSERT_EQ(nBytes, 4u * sizeof(double));
    ASSERT_EQ(bytes.size(), sizeof(std::uint64_t) + nBytes);

    std::vector<double> vals(4);
    std::memcpy(vals.data(), bytes.data() + sizeof(std::uint64_t), nBytes);
    for (int i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(vals[i], static_cast<double>(i) + 0.25);
    }
}
