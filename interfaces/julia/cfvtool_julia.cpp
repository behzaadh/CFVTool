/**
 * @file cfvtool_julia.cpp
 * @brief C functions for the Julia package in CFVTool/, which calls them with `@ccall`.
 *
 * Julia owns all arrays, also those for the results, because it knows their sizes from the mesh. Only a
 * sparse matrix is created here and then copied with cfv_moveMatrix. The structures below have a twin in
 * CFVTool/src/library.jl. Every function returns 0, 1 (invalid argument) or 2 (other error).
 */

#include "../common.hpp"

#ifdef CFVTOOL_ENABLE_FLUID_PROPERTIES
#include "physics/FluidProperties.hpp"
#include "physics/SteamTables.hpp"
#endif

#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>

#ifdef _WIN32
#define CFV_EXPORT extern "C" __declspec(dllexport)
#else
#define CFV_EXPORT extern "C" __attribute__((visibility("default")))
#endif

using namespace CFVTool;
using namespace CFVTool::interfaces;

namespace
{

    // ---- Structures shared with Julia -----------------------------------------------------------

    struct Mesh
    {
        double dimension;
        std::int64_t cells[3];
        const double *faces[3]; ///< one more than cells; unused axes have no values
    };

    struct Field
    {
        Mesh mesh;
        double *values[3]; ///< a cell field has only the first
    };

    struct Side
    {
        const double *a, *b, *c;
        std::int64_t periodic;
    };

    struct Boundary
    {
        Mesh mesh;
        Side sides[6]; ///< left, right, bottom, top, back, front
    };

    /** SparseMatrixCSC of Julia. Its indices start at 1. */
    struct Matrix
    {
        std::int64_t rows, columns;
        const std::int64_t *starts, *indices;
        const double *values;
    };

    struct Options
    {
        std::int64_t iterative, library, diagonal, maxIterations, fillFactor, restart;
        double tolerance, dropTolerance;
    };

    // ---- From Julia -----------------------------------------------------------------------------

    MeshStructure toMesh(const Mesh &mesh)
    {
        std::vector<VectorXd> faces;
        for (int axis = 0; axis < rankOf(mesh.dimension); ++axis)
            faces.push_back(Eigen::Map<const VectorXd>(mesh.faces[axis], mesh.cells[axis] + 1));
        return meshFromFaces(mesh.dimension, faces);
    }

    void read(MatrixXd &target, const double *values) { std::copy_n(values, target.size(), target.data()); }

    CellVariable toCell(const Field &field)
    {
        CellVariable f = createCellVariable(toMesh(field.mesh), 0.0);
        read(f.Value, field.values[0]);
        return f;
    }

    FaceVariable toFace(const Field &field)
    {
        FaceVariable f = createFaceVariable(toMesh(field.mesh), 0.0);
        MatrixXd *parts[] = {&f.Xvalue, &f.Yvalue, &f.Zvalue};
        for (int axis = 0; axis < rankOf(f.Domain.Dimension); ++axis)
            read(*parts[axis], field.values[axis]);
        return f;
    }

    BoundaryCondition toBoundary(const Boundary &boundary)
    {
        BoundaryCondition BC = createBC(toMesh(boundary.mesh));
        sBC *sides[] = {&BC.Left, &BC.Right, &BC.Bottom, &BC.Top, &BC.Back, &BC.Front};
        for (int i = 0; i < 2 * rankOf(BC.Domain.Dimension); ++i)
        {
            const Side &side = boundary.sides[i];
            read(sides[i]->A, side.a);
            read(sides[i]->B, side.b);
            read(sides[i]->C, side.c);
            sides[i]->Periodic = side.periodic != 0;
        }
        return BC;
    }

    SpMat toSparse(const Matrix &matrix)
    {
        const std::int64_t count = matrix.starts[matrix.columns] - 1;
        constexpr std::int64_t most = std::numeric_limits<int>::max();
        if (count > most || matrix.rows > most || matrix.columns > most)
            throw std::invalid_argument("the matrix is too large");
        SpMat M(static_cast<Index>(matrix.rows), static_cast<Index>(matrix.columns));
        M.resizeNonZeros(static_cast<Index>(count));
        const auto fromZero = [](std::int64_t i)
        { return static_cast<int>(i - 1); };
        std::transform(matrix.starts, matrix.starts + matrix.columns + 1, M.outerIndexPtr(), fromZero);
        std::transform(matrix.indices, matrix.indices + count, M.innerIndexPtr(), fromZero);
        std::copy_n(matrix.values, count, M.valuePtr());
        return M;
    }

    Eigen::Map<const VectorXd> toVector(const double *values, std::int64_t count) { return {values, static_cast<Index>(count)}; }

    /** Right-hand side with one value per cell, ghost cells included. */
    Eigen::Map<const VectorXd> toVector(const double *values, const MeshStructure &mesh)
    {
        Index count = 1;
        for (Index n : cellShape(mesh))
            count *= n;
        return {values, count};
    }

    SolverOptions toOptions(const Options &in)
    {
        constexpr SolverLibrary libraries[] = {SolverLibrary::Automatic, SolverLibrary::Eigen, SolverLibrary::MKL};
        SolverOptions options;
        options.solver = in.iterative ? LinearSolver::Iterative : LinearSolver::Direct;
        options.library = libraries[in.library];
        options.preconditioner = in.diagonal ? Preconditioner::Diagonal : Preconditioner::ILUT;
        options.maxIterations = static_cast<int>(in.maxIterations);
        options.fillFactor = static_cast<int>(in.fillFactor);
        options.restart = static_cast<int>(in.restart);
        options.tolerance = in.tolerance;
        options.dropTolerance = in.dropTolerance;
        return options;
    }

    // ---- To Julia -------------------------------------------------------------------------------

    template <typename Values>
    void write(const Values &values, double *target) { std::copy_n(values.data(), values.size(), target); }

    void write(const CellVariable &f, const Field &target) { write(f.Value, target.values[0]); }

    /** FaceVariable or CellVector. */
    template <typename Components>
    void writeParts(const Components &f, const Field &target)
    {
        const MatrixXd *parts[] = {&f.Xvalue, &f.Yvalue, &f.Zvalue};
        for (int axis = 0; axis < rankOf(f.Domain.Dimension); ++axis)
            write(*parts[axis], target.values[axis]);
    }

    void write(SpMat M, SpMat **target)
    {
        M.makeCompressed();
        *target = new SpMat(std::move(M));
    }

    void write(std::tuple<SpMat, VectorXd> system, SpMat **M, double *RHS)
    {
        write(std::get<1>(system), RHS);
        write(std::move(std::get<0>(system)), M);
    }

    // ---- Errors ---------------------------------------------------------------------------------

    thread_local std::string lastError;

    /** Run \p f and turn an exception into a number, because it must not reach Julia. */
    template <typename Function>
    int guarded(Function f) noexcept
    {
        try
        {
            f();
            return 0;
        }
        catch (const std::invalid_argument &e)
        {
            lastError = e.what();
            return 1;
        }
        catch (const std::exception &e)
        {
            lastError = e.what();
            return 2;
        }
    }

} // namespace

CFV_EXPORT const char *cfv_lastError() { return lastError.c_str(); }

// ---- Meshes and boundary conditions -----------------------------------------------------------------

/** Positions of the faces of a mesh with equal cells. */
CFV_EXPORT int cfv_uniformFaces(double dimension, const double *cells, const double *lengths, double *const *faces)
{
    return guarded([&]
                   {
                       const int rank = rankOf(dimension);
                       const MeshStructure mesh = uniformMesh(dimension, {cells, cells + rank}, {lengths, lengths + rank});
                       const VectorXd *positions[] = {&mesh.Facecenters.X, &mesh.Facecenters.Y, &mesh.Facecenters.Z};
                       for (int axis = 0; axis < rank; ++axis)
                           write(*positions[axis], faces[axis]); });
}

/** Cell widths, with ghost cells, and positions of the cell centres. Also checks the faces. */
CFV_EXPORT int cfv_meshCells(const Mesh *in, double *const *sizes, double *const *centers)
{
    return guarded([&]
                   {
                       const MeshStructure mesh = toMesh(*in);
                       const VectorXd *from[] = {&mesh.Cellsize.X, &mesh.Cellsize.Y, &mesh.Cellsize.Z};
                       const VectorXd *middle[] = {&mesh.Cellcenters.X, &mesh.Cellcenters.Y, &mesh.Cellcenters.Z};
                       for (int axis = 0; axis < rankOf(mesh.Dimension); ++axis)
                       {
                           write(*from[axis], sizes[axis]);
                           write(*middle[axis], centers[axis]);
                       } });
}

CFV_EXPORT int cfv_boundaryCondition(const Boundary *BC, SpMat **M, double *RHS)
{
    return guarded([&]
                   { write(boundaryCondition(toBoundary(*BC)), M, RHS); });
}

// ---- Fields -----------------------------------------------------------------------------------------

/** \p values: one per cell, with ghost cells if \p padded. \p BC can be null. */
CFV_EXPORT int cfv_createCellVariable(const Field *out, const double *values, std::int64_t padded, const Boundary *BC)
{
    return guarded([&]
                   {
                       const CellVariable zero = createCellVariable(toMesh(out->mesh), 0.0);
                       MatrixXd start = padded ? zero.Value : interiorValues(zero);
                       read(start, values);
                       BoundaryCondition boundary;
                       if (BC)
                           boundary = toBoundary(*BC);
                       write(createCellVariable(zero.Domain, start, BC ? &boundary : nullptr), *out); });
}

CFV_EXPORT int cfv_cellVolume(const Field *out)
{
    return guarded([&]
                   { write(cellVolume(toMesh(out->mesh)), *out); });
}

CFV_EXPORT int cfv_domainInt(const Field *phi, double *out)
{
    return guarded([&]
                   { *out = domainInt(toCell(*phi)); });
}

/** Functions that turn a cell field into a face field. */
#define CFV_ON_FACES(name)                                         \
    CFV_EXPORT int cfv_##name(const Field *phi, const Field *out)  \
    {                                                              \
        return guarded([&]                                         \
                       { writeParts(name(toCell(*phi)), *out); }); \
    }
CFV_ON_FACES(harmonicMean)
CFV_ON_FACES(arithmeticMean)
CFV_ON_FACES(geometricMean)
CFV_ON_FACES(linearMean)
CFV_ON_FACES(gradientTerm)
CFV_ON_FACES(gradientCellTerm) // a vector per cell
#undef CFV_ON_FACES

CFV_EXPORT int cfv_upwindMean(const Field *phi, const Field *u, const Field *out)
{
    return guarded([&]
                   { writeParts(upwindMean(toCell(*phi), toFace(*u)), *out); });
}

CFV_EXPORT int cfv_tvdMean(const Field *phi, const Field *u, const char *limiter, const Field *out)
{
    return guarded([&]
                   { writeParts(tvdMean(toCell(*phi), toFace(*u), limiter), *out); });
}

// ---- Terms of the equation --------------------------------------------------------------------------

CFV_EXPORT int cfv_diffusionTerm(const Field *D, SpMat **M)
{
    return guarded([&]
                   { write(diffusionTerm(toFace(*D)), M); });
}

CFV_EXPORT int cfv_convectionTerm(const Field *u, SpMat **M)
{
    return guarded([&]
                   { write(convectionTerm(toFace(*u)), M); });
}

CFV_EXPORT int cfv_convectionUpwindTerm(const Field *u, SpMat **M)
{
    return guarded([&]
                   { write(convectionUpwindTerm(toFace(*u)), M); });
}

CFV_EXPORT int cfv_convectionTvdTerm(const Field *u, const Field *phi, const char *limiter, SpMat **M, double *RHS)
{
    return guarded([&]
                   { write(convectionTvdTerm(toFace(*u), toCell(*phi), limiter), M, RHS); });
}

CFV_EXPORT int cfv_convectionTvdRHS(const Field *u, const Field *phi, const char *limiter, double *RHS)
{
    return guarded([&]
                   { write(convectionTvdRHS(toFace(*u), toCell(*phi), limiter), RHS); });
}

CFV_EXPORT int cfv_transientTerm(const Field *old, double dt, const Field *alfa, SpMat **M, double *RHS)
{
    return guarded([&]
                   { write(transientTerm(toCell(*old), dt, toCell(*alfa)), M, RHS); });
}

CFV_EXPORT int cfv_linearSourceTerm(const Field *k, SpMat **M)
{
    return guarded([&]
                   { write(linearSourceTerm(toCell(*k)), M); });
}

CFV_EXPORT int cfv_constantSourceTerm(const Field *s, double *RHS)
{
    return guarded([&]
                   { write(constantSourceTerm(toCell(*s)), RHS); });
}

CFV_EXPORT int cfv_divergenceTerm(const Field *F, double *RHS)
{
    return guarded([&]
                   { write(divergenceTerm(toFace(*F)), RHS); });
}

CFV_EXPORT int cfv_ddtTerm(const Field *phi, const Field *old, double dt, const Boundary *BC, const Field *out)
{
    return guarded([&]
                   { write(ddtTerm(toCell(*phi), toCell(*old), dt, toBoundary(*BC)), *out); });
}

CFV_EXPORT int cfv_RhieChow(const Field *U, const Field *V, const Field *U_aP, const Field *V_aP, const Field *P,
                            const Field *dPdx, const Field *dPdy, const Field *out)
{
    return guarded([&]
                   { writeParts(RhieChow(toCell(*U), toCell(*V), toCell(*U_aP), toCell(*V_aP), toCell(*P), toCell(*dPdx), toCell(*dPdy)), *out); });
}

// ---- Sparse matrices --------------------------------------------------------------------------------

CFV_EXPORT void cfv_matrixSize(const SpMat *M, std::int64_t *size)
{
    size[0] = M->rows();
    size[1] = M->cols();
    size[2] = M->nonZeros();
}

/** Copy a matrix of this library to the arrays of Julia and delete it. */
CFV_EXPORT void cfv_moveMatrix(SpMat *M, std::int64_t *starts, std::int64_t *indices, double *values)
{
    const std::unique_ptr<SpMat> owner(M);
    const auto fromOne = [](int i)
    { return static_cast<std::int64_t>(i) + 1; };
    std::transform(M->outerIndexPtr(), M->outerIndexPtr() + M->cols() + 1, starts, fromOne);
    std::transform(M->innerIndexPtr(), M->innerIndexPtr() + M->nonZeros(), indices, fromOne);
    std::copy_n(M->valuePtr(), M->nonZeros(), values);
}

// ---- Solvers ----------------------------------------------------------------------------------------

CFV_EXPORT int cfv_hasMKL() { return hasMKL() ? 1 : 0; }
CFV_EXPORT int cfv_hasOpenMP() { return hasOpenMP() ? 1 : 0; }

CFV_EXPORT int cfv_setMKLFolder(const char *folder)
{
    return guarded([&]
                   { setMKLFolder(folder); });
}

CFV_EXPORT int cfv_setSolverThreads(std::int64_t threads)
{
    return guarded([&]
                   { setSolverThreads(static_cast<int>(std::clamp<std::int64_t>(threads, 0, std::numeric_limits<int>::max()))); });
}

CFV_EXPORT int cfv_createSolver(const Options *options, PDESolver **solver)
{
    return guarded([&]
                   { *solver = new PDESolver(toOptions(*options)); });
}

CFV_EXPORT void cfv_deleteSolver(PDESolver *solver) { delete solver; }

/** Solve M x = RHS; \p x has as many values as the matrix has columns. */
CFV_EXPORT int cfv_solve(PDESolver *solver, const Matrix *M, const double *RHS, double *x)
{
    return guarded([&]
                   { write(solver->solveLinearSystem(toSparse(*M), toVector(RHS, M->rows)), x); });
}

CFV_EXPORT void cfv_solverCounts(const PDESolver *solver, std::int64_t *counts)
{
    counts[0] = solver->analysisCount();
    counts[1] = solver->factorizationCount();
}

/** \p alfa can be null. */
CFV_EXPORT int cfv_solveExplicitPDE(const Field *old, double dt, const double *RHS, const Boundary *BC, const Field *alfa, const Field *out)
{
    return guarded([&]
                   {
                       const CellVariable phi = toCell(*old);
                       const VectorXd b = toVector(RHS, phi.Domain);
                       const BoundaryCondition boundary = toBoundary(*BC);
                       write(alfa ? solveExplicitPDE(phi, dt, b, boundary, toCell(*alfa)) : solveExplicitPDE(phi, dt, b, boundary), *out); });
}

// ---- Output and physics -----------------------------------------------------------------------------

CFV_EXPORT int cfv_exportVtu(const Field *phi, const char *path, std::int64_t binary)
{
    return guarded([&]
                   {
                       const CellVariable f = toCell(*phi);
                       exportVtu(f.Domain, f, toPath(path), binary ? VtuFormat::Binary : VtuFormat::Ascii); });
}

/** Random permeability; \p normal can be null, or have Nx x Ny standard normal numbers. */
CFV_EXPORT int cfv_field2d(const double *normal, std::int64_t Nx, std::int64_t Ny, double k_avg, double V_dp, double clx, double cly,
                           std::int64_t seed, double *out)
{
    return guarded([&]
                   {
                       if (normal)
                           write(field2d(Eigen::Map<const MatrixXd>(normal, Nx, Ny), k_avg, V_dp, clx, cly), out);
                       else
                           write(field2d(static_cast<int>(Nx), static_cast<int>(Ny), k_avg, V_dp, clx, cly, static_cast<unsigned>(seed)), out); });
}

/**
 * Address of a function of numbers, or null. Julia calls it directly, so the function must not throw.
 * Functions with several results write them to their last argument.
 */
CFV_EXPORT const void *cfv_function(const char *name)
{
#define CFV_FUNCTION(name) {#name, reinterpret_cast<const void *>(&name)}
#define CFV_STEAM(name)                                            \
    {                                                              \
        "IF97." #name, reinterpret_cast<const void *>(&IF97::name) \
    }
    static const std::map<std::string, const void *> functions = {
        CFV_FUNCTION(sw_normalized),
        CFV_FUNCTION(krw),
        CFV_FUNCTION(kro),
        CFV_FUNCTION(dkrwdsw),
        CFV_FUNCTION(dkrodsw),
        CFV_FUNCTION(pc_drain),
        CFV_FUNCTION(dpc_drain),
        CFV_FUNCTION(pc_imb),
        CFV_FUNCTION(dpc_imb),
        CFV_FUNCTION(sw_zero_pc_imb),
#ifdef CFVTOOL_ENABLE_FLUID_PROPERTIES
        CFV_FUNCTION(CO2GasDensity),
        CFV_FUNCTION(P_given_TVN),
        CFV_FUNCTION(h_given_TVN),
        CFV_FUNCTION(T_given_hP),
        CFV_FUNCTION(JacobsenStewart_N2),
        CFV_FUNCTION(N2viscosity),
        {"V_given_TPN_number", reinterpret_cast<const void *>(+[](double T, double P, double N, double phase)
                                                              { return V_given_TPN(T, P, N, phase == 0.0 ? CO2Phase::Stable : phase == 1.0 ? CO2Phase::Vapour
                                                                                                                                           : CO2Phase::Liquid); })},
        {"DuanSun", reinterpret_cast<const void *>(+[](double T, double p, double m_salt, double *out)
                                                   {
                                                       const auto r = DuanSun(T, p, m_salt);
                                                       out[0] = r.m_CO2;
                                                       out[1] = r.y_CO2; })},
        {"DuanLiquidDensity", reinterpret_cast<const void *>(+[](double T, double p, double x_CO2, double x_salt, double *out)
                                                             {
                                                                 const auto r = DuanLiquidDensity(T, p, x_CO2, x_salt);
                                                                 out[0] = r.rho;
                                                                 out[1] = r.rho_brine; })},
        {"ViscosityCO2brine", reinterpret_cast<const void *>(+[](double T, double p, double x_CO2, double m_salt, double *out)
                                                             {
                                                                 const auto r = ViscosityCO2brine(T, p, x_CO2, m_salt);
                                                                 out[0] = r.mu;
                                                                 out[1] = r.mu_water;
                                                                 out[2] = r.mu_brine; })},
        {"ViscosityCO2Water", reinterpret_cast<const void *>(+[](double T, double p, double x_CO2, double *out)
                                                             {
                                                                 const auto r = ViscosityCO2Water(T, p, x_CO2);
                                                                 out[0] = r.mu;
                                                                 out[1] = r.mu_water;
                                                                 out[2] = r.mu_brine; })},
        CFV_STEAM(psat_T),
        CFV_STEAM(Tsat_p),
        CFV_STEAM(dTsatdpsat_p),
        CFV_STEAM(v_pT),
        CFV_STEAM(h_pT),
        CFV_STEAM(mu_pT),
        CFV_STEAM(k_pT),
        CFV_STEAM(T_ph),
        CFV_STEAM(v_ph),
        CFV_STEAM(cp_ph),
        CFV_STEAM(mu_ph),
        CFV_STEAM(k_ph),
        CFV_STEAM(dvdp_ph),
        CFV_STEAM(dvdh_ph),
        CFV_STEAM(dTdp_ph),
        CFV_STEAM(dmudp_ph),
        CFV_STEAM(dmudh_ph),
        CFV_STEAM(vL_p),
        CFV_STEAM(vV_p),
        CFV_STEAM(hL_p),
        CFV_STEAM(hV_p),
        CFV_STEAM(dhLdp_p),
        CFV_STEAM(dhVdp_p),
#endif
    };
#undef CFV_FUNCTION
#undef CFV_STEAM
    const auto found = functions.find(name);
    return found == functions.end() ? nullptr : found->second;
}
