/**
 * @file cfvtool_mex.cpp
 * @brief MATLAB interface: `[out1, ...] = cfvtool_mex('name', in1, ...)`, called by the functions in +cfvtool.
 *
 * Meshes and boundary conditions are structures. Fields are objects of the classes in +cfvtool.
 * Only the solvers of the class cfvtool.PDESolver are kept between two calls.
 */

#include "../common.hpp"

#include <mex.h>
#if defined(_WIN32) && defined(_OPENMP)
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <functional>
#include <map>
#include <optional>

using namespace CFVTool;
using namespace CFVTool::interfaces;

namespace
{

    using Inputs = std::vector<const mxArray *>;
    using Outputs = std::vector<mxArray *>;

    [[noreturn]] void invalid(const std::string &message)
    {
        throw std::invalid_argument(message);
    }

    // ---- From MATLAB ----------------------------------------------------------------------------

    /** Field of a structure or property of an object. */
    const mxArray *get(const mxArray *object, const char *name)
    {
        const mxArray *value = nullptr;
        if (mxIsStruct(object))
            value = mxGetField(object, 0, name);
        else if (!mxIsNumeric(object) && !mxIsChar(object) && !mxIsLogical(object) && !mxIsCell(object))
            value = mxGetProperty(object, 0, name);
        if (!value)
            invalid(std::string("an argument has no field '") + name + "'; is it the right type?");
        return value;
    }

    double toNumber(const mxArray *a)
    {
        if (!(mxIsNumeric(a) || mxIsLogical(a)) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1)
            invalid("expected a real number");
        return mxGetScalar(a);
    }

    std::string toText(const mxArray *a)
    {
        char *text = mxIsChar(a) ? mxArrayToUTF8String(a) : nullptr;
        if (!text)
            invalid("expected a character vector, such as 'SUPERBEE'");
        const std::string result = text;
        mxFree(text);
        return result;
    }

    Eigen::Map<const VectorXd> toValues(const mxArray *a)
    {
        if (!mxIsDouble(a) || mxIsComplex(a) || mxIsSparse(a))
            invalid("expected a full, real array of type double");
        return {mxGetDoubles(a), static_cast<Index>(mxGetNumberOfElements(a))};
    }

    /** Values for a matrix of the library: one number for all, or as many as it has elements. */
    void fill(MatrixXd &target, const mxArray *a, const char *what)
    {
        const auto values = toValues(a);
        if (values.size() == 1)
            target.setConstant(values[0]);
        else if (values.size() == target.size())
            target = Eigen::Map<const MatrixXd>(values.data(), target.rows(), target.cols());
        else
            invalid(std::string(what) + " has " + std::to_string(values.size()) + " values, but the mesh needs " +
                    std::to_string(target.size()));
    }

    MeshStructure toMesh(const mxArray *a)
    {
        const double dimension = toNumber(get(a, "dimension"));
        const mxArray *faces = get(a, "facecenters");
        std::vector<VectorXd> positions;
        const char *names[] = {"x", "y", "z"};
        for (int axis = 0; axis < rankOf(dimension); ++axis)
            positions.push_back(toValues(get(faces, names[axis])));
        return meshFromFaces(dimension, positions);
    }

    CellVariable toCell(const mxArray *a)
    {
        CellVariable f = createCellVariable(toMesh(get(a, "domain")), 0.0);
        fill(f.Value, get(a, "value"), "the cell field");
        return f;
    }

    FaceVariable toFace(const mxArray *a)
    {
        FaceVariable f = createFaceVariable(toMesh(get(a, "domain")), 0.0);
        MatrixXd *parts[] = {&f.Xvalue, &f.Yvalue, &f.Zvalue};
        const char *names[] = {"xvalue", "yvalue", "zvalue"};
        for (int axis = 0; axis < rankOf(f.Domain.Dimension); ++axis)
            fill(*parts[axis], get(a, names[axis]), "a component of the face field");
        return f;
    }

    void toSide(sBC &side, const mxArray *a)
    {
        fill(side.A, get(a, "a"), "a boundary coefficient");
        fill(side.B, get(a, "b"), "a boundary coefficient");
        fill(side.C, get(a, "c"), "a boundary coefficient");
        side.Periodic = toNumber(get(a, "periodic")) != 0.0;
    }

    BoundaryCondition toBoundary(const mxArray *a)
    {
        BoundaryCondition BC = createBC(toMesh(get(a, "domain")));
        const int rank = rankOf(BC.Domain.Dimension);
        toSide(BC.Left, get(a, "left"));
        toSide(BC.Right, get(a, "right"));
        if (rank > 1)
        {
            toSide(BC.Bottom, get(a, "bottom"));
            toSide(BC.Top, get(a, "top"));
        }
        if (rank > 2)
        {
            toSide(BC.Back, get(a, "back"));
            toSide(BC.Front, get(a, "front"));
        }
        return BC;
    }

    SpMat toSparse(const mxArray *a)
    {
        if (!mxIsSparse(a) || !mxIsDouble(a) || mxIsComplex(a))
            invalid("expected a real sparse matrix");
        const mwIndex *starts = mxGetJc(a), *rows = mxGetIr(a);
        const mwSize columns = mxGetN(a);
        const mwIndex count = starts[columns];
        if (count > static_cast<mwIndex>(std::numeric_limits<int>::max()))
            invalid("the matrix has too many entries");
        SpMat M(static_cast<Index>(mxGetM(a)), static_cast<Index>(columns));
        M.resizeNonZeros(static_cast<Index>(count));
        std::transform(starts, starts + columns + 1, M.outerIndexPtr(), [](mwIndex i)
                       { return static_cast<int>(i); });
        std::transform(rows, rows + count, M.innerIndexPtr(), [](mwIndex i)
                       { return static_cast<int>(i); });
        std::copy_n(mxGetDoubles(a), count, M.valuePtr());
        return M;
    }

    /**
     * Solver options from pairs such as 'solver', 'iterative', 'tolerance', 1e-8.
     * usesMatlab: the functions in +cfvtool should solve with MATLAB, and with these options if that fails.
     */
    SolverOptions toOptions(const Inputs &in, std::size_t first, bool *usesMatlab = nullptr)
    {
        const auto lower = [](std::string text)
        {
            std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c)
                           { return static_cast<char>(std::tolower(c)); });
            return text;
        };
        const auto choose = [&](const mxArray *a, const auto &choices)
        {
            const std::string text = lower(toText(a));
            for (const auto &[name, value] : choices)
            {
                if (text == name)
                    return value;
            }
            std::string message = "unknown option '" + text + "'; choose";
            for (const auto &choice : choices)
                message += std::string(" '") + choice.first + "'";
            invalid(message);
        };
        const auto count = [](const mxArray *a)
        {
            const double value = toNumber(a);
            if (!(value >= 1.0 && value <= 1e9))
                invalid("the number of iterations, the restart and the fill must be at least 1");
            return static_cast<int>(value);
        };

        SolverOptions options;
        std::optional<SolverLibrary> library = SolverLibrary::Automatic; // empty: MATLAB
        if ((in.size() - first) % 2 != 0)
            invalid("solver options come in pairs: 'solver', 'iterative', ...");
        for (std::size_t i = first; i < in.size(); i += 2)
        {
            const std::string name = lower(toText(in[i]));
            const mxArray *value = in[i + 1];
            if (name == "solver")
                options.solver = choose(value, std::map<std::string, LinearSolver>{{"direct", LinearSolver::Direct}, {"iterative", LinearSolver::Iterative}});
            else if (name == "library")
                library = choose(value, std::map<std::string, std::optional<SolverLibrary>>{{"automatic", SolverLibrary::Automatic}, {"eigen", SolverLibrary::Eigen}, {"mkl", SolverLibrary::MKL}, {"matlab", std::nullopt}});
            else if (name == "preconditioner")
                options.preconditioner = choose(value, std::map<std::string, Preconditioner>{{"ilut", Preconditioner::ILUT}, {"diagonal", Preconditioner::Diagonal}});
            else if (name == "tolerance")
                options.tolerance = toNumber(value);
            else if (name == "maxiterations")
                options.maxIterations = count(value);
            else if (name == "droptolerance")
                options.dropTolerance = toNumber(value);
            else if (name == "fillfactor")
                options.fillFactor = count(value);
            else if (name == "restart")
                options.restart = count(value);
            else
                invalid("unknown solver option '" + name + "'");
        }
        const bool direct = options.solver == LinearSolver::Direct;
        if (!library && !direct)
            invalid("'library', 'matlab' has no iterative solver; choose 'eigen' or 'mkl'");
        options.library = library.value_or(SolverLibrary::Automatic);
        if (usesMatlab)
            *usesMatlab = direct && (!library || (*library == SolverLibrary::Automatic && !hasMKL()));
        return options;
    }

    // ---- To MATLAB ------------------------------------------------------------------------------

    mxArray *fromNumber(double value) { return mxCreateDoubleScalar(value); }

    mxArray *fromValues(const double *values, Index count, const Shape &shape)
    {
        std::vector<mwSize> size(shape.begin(), shape.end());
        while (size.size() < 2)
            size.push_back(1);
        mxArray *a = mxCreateNumericArray(size.size(), size.data(), mxDOUBLE_CLASS, mxREAL);
        std::copy_n(values, count, mxGetDoubles(a));
        return a;
    }
    mxArray *fromVector(const VectorXd &v) { return fromValues(v.data(), v.size(), {v.size()}); }
    mxArray *fromMatrix(const MatrixXd &m, const Shape &shape)
    {
        return m.size() == 0 ? mxCreateDoubleMatrix(0, 0, mxREAL) : fromValues(m.data(), m.size(), shape);
    }

    mxArray *fromSparse(SpMat M)
    {
        M.prune([](Index, Index, double value)
                { return value != 0.0; }); // MATLAB stores no zeros
        mxArray *a = mxCreateSparse(M.rows(), M.cols(), std::max<Index>(M.nonZeros(), 1), mxREAL);
        std::copy_n(M.outerIndexPtr(), M.cols() + 1, mxGetJc(a));
        std::copy_n(M.innerIndexPtr(), M.nonZeros(), mxGetIr(a));
        std::copy_n(M.valuePtr(), M.nonZeros(), mxGetDoubles(a));
        return a;
    }

    mxArray *fromFields(const std::vector<std::pair<const char *, mxArray *>> &fields)
    {
        mxArray *a = mxCreateStructMatrix(1, 1, 0, nullptr);
        for (const auto &[name, value] : fields)
        {
            mxAddField(a, name);
            mxSetField(a, 0, name, value);
        }
        return a;
    }

    template <typename Coordinates>
    mxArray *fromCoordinates(const Coordinates &c)
    {
        return fromFields({{"x", fromVector(c.X)}, {"y", fromVector(c.Y)}, {"z", fromVector(c.Z)}});
    }

    mxArray *fromMesh(const MeshStructure &mesh)
    {
        const Shape dims = interiorShape(mesh);
        mxArray *size = mxCreateDoubleMatrix(1, dims.size(), mxREAL);
        std::copy(dims.begin(), dims.end(), mxGetDoubles(size));
        return fromFields({{"dimension", fromNumber(mesh.Dimension)},
                           {"dims", size},
                           {"cellsize", fromCoordinates(mesh.Cellsize)},
                           {"cellcenters", fromCoordinates(mesh.Cellcenters)},
                           {"facecenters", fromCoordinates(mesh.Facecenters)}});
    }

    /** Call the constructor of a MATLAB class. */
    mxArray *construct(const char *name, std::vector<mxArray *> arguments)
    {
        mxArray *result = nullptr;
        if (mexCallMATLABWithTrap(1, &result, static_cast<int>(arguments.size()), arguments.data(), name) != nullptr)
        {
            throw std::runtime_error(std::string("cannot create ") + name + "; is the folder that contains +cfvtool on the path?");
        }
        return result;
    }

    mxArray *fromCell(const CellVariable &f)
    {
        return construct("cfvtool.CellVariable", {fromMesh(f.Domain), fromMatrix(f.Value, cellShape(f.Domain))});
    }

    mxArray *fromFace(const FaceVariable &f)
    {
        return construct("cfvtool.FaceVariable", {fromMesh(f.Domain), fromMatrix(f.Xvalue, faceShape(f.Domain, 0)),
                                                  fromMatrix(f.Yvalue, faceShape(f.Domain, 1)), fromMatrix(f.Zvalue, faceShape(f.Domain, 2))});
    }

    mxArray *fromVectorField(const CellVector &f)
    {
        const Shape shape = interiorShape(f.Domain);
        return construct("cfvtool.CellVector", {fromMesh(f.Domain), fromMatrix(f.Xvalue, shape), fromMatrix(f.Yvalue, shape), fromMatrix(f.Zvalue, shape)});
    }

    mxArray *fromSide(const sBC &side)
    {
        const auto values = [](const MatrixXd &m)
        { return fromMatrix(m, {m.rows(), m.cols()}); };
        return fromFields({{"a", values(side.A)}, {"b", values(side.B)}, {"c", values(side.C)}, {"periodic", fromNumber(0.0)}});
    }

    mxArray *fromBoundary(const BoundaryCondition &BC)
    {
        return fromFields({{"domain", fromMesh(BC.Domain)}, {"left", fromSide(BC.Left)}, {"right", fromSide(BC.Right)}, {"bottom", fromSide(BC.Bottom)}, {"top", fromSide(BC.Top)}, {"back", fromSide(BC.Back)}, {"front", fromSide(BC.Front)}});
    }

    Outputs fromSystem(const std::tuple<SpMat, VectorXd> &system)
    {
        return {fromSparse(std::get<0>(system)), fromVector(std::get<1>(system))};
    }

    // ---- Functions ------------------------------------------------------------------------------

    struct Command
    {
        std::size_t least, most; ///< number of inputs
        std::function<Outputs(const Inputs &)> run;
    };

    constexpr std::size_t any = 1000;

    Command meshCommand(double dimension)
    {
        const std::size_t rank = rankOf(dimension);
        return {rank, 2 * rank, [=](const Inputs &in) -> Outputs
                {
                    if (in.size() == rank)
                    {
                        std::vector<VectorXd> faces;
                        for (const mxArray *a : in)
                            faces.push_back(toValues(a));
                        return {fromMesh(meshFromFaces(dimension, faces))};
                    }
                    std::vector<double> numbers;
                    for (const mxArray *a : in)
                        numbers.push_back(toNumber(a));
                    const auto middle = numbers.begin() + rank;
                    return {fromMesh(uniformMesh(dimension, {numbers.begin(), middle}, {middle, numbers.end()}))};
                }};
    }

    /** Average of a cell field on the faces. */
    Command meanCommand(FaceVariable (*mean)(const CellVariable &))
    {
        return {1, 1, [=](const Inputs &in) -> Outputs
                { return {fromFace(mean(toCell(in[0])))}; }};
    }

    /** Function of numbers. The first argument can be an array of any size. */
    template <typename... Numbers>
    Command numberCommand(double (*f)(Numbers...))
    {
        constexpr std::size_t count = sizeof...(Numbers);
        return {count, count, [=](const Inputs &in) -> Outputs
                {
                    std::array<double, sizeof...(Numbers)> x{};
                    for (std::size_t i = 1; i < count; ++i)
                        x[i] = toNumber(in[i]);
                    const auto values = toValues(in[0]);
                    mxArray *result = mxCreateNumericArray(mxGetNumberOfDimensions(in[0]), mxGetDimensions(in[0]), mxDOUBLE_CLASS, mxREAL);
                    for (Index i = 0; i < values.size(); ++i)
                    {
                        x[0] = values[i];
                        mxGetDoubles(result)[i] = std::apply(f, x);
                    }
                    return {result};
                }};
    }

    std::string limiterOf(const Inputs &in) { return in.size() > 2 ? toText(in[2]) : "SUPERBEE"; }

    /** Solvers of the objects cfvtool.PDESolver, which know them by their number. */
    std::map<double, PDESolver> &keptSolvers()
    {
        static std::map<double, PDESolver> solvers;
        return solvers;
    }

    PDESolver &toSolver(const mxArray *a)
    {
        const auto solver = keptSolvers().find(toNumber(a));
        if (solver == keptSolvers().end())
            invalid("this PDESolver no longer exists; create a new one");
        return solver->second;
    }

    const std::map<std::string, Command> &commands()
    {
        static const std::map<std::string, Command> table = {
            {"createMesh1D", meshCommand(eCartesian_1D)},
            {"createMeshCylindrical1D", meshCommand(eCylindrical_1D)},
            {"createMeshSpherical1D", meshCommand(eSpherical_1D)},
            {"createMesh2D", meshCommand(eCartesian_2D)},
            {"createMeshCylindrical2D", meshCommand(eCylindrical_2D)},
            {"createMeshRadial2D", meshCommand(eRadial_2D)},
            {"createMesh3D", meshCommand(eCartesian_3D)},
            {"createMeshCylindrical3D", meshCommand(eCylindrical_3D)},
            {"createMeshSpherical3D", meshCommand(eSpherical_3D)},

            {"createBC", {1, 1, [](const Inputs &in) -> Outputs
                          { return {fromBoundary(createBC(toMesh(in[0])))}; }}},
            {"boundaryCondition", {1, 1, [](const Inputs &in)
                                   { return fromSystem(boundaryCondition(toBoundary(in[0]))); }}},

            {"createCellVariable", {2, 3, [](const Inputs &in) -> Outputs
                                    {
                                        const MeshStructure mesh = toMesh(in[0]);
                                        MatrixXd values = interiorValues(createCellVariable(mesh, 0.0));
                                        const CellVariable padded = createCellVariable(mesh, 0.0);
                                        if (static_cast<Index>(mxGetNumberOfElements(in[1])) == padded.Value.size() && padded.Value.size() > 1)
                                            values = padded.Value;
                                        fill(values, in[1], "the cell field");
                                        if (in.size() > 2)
                                        {
                                            const BoundaryCondition BC = toBoundary(in[2]);
                                            return {fromCell(createCellVariable(mesh, values, &BC))};
                                        }
                                        return {fromCell(createCellVariable(mesh, values))};
                                    }}},
            {"createFaceVariable", {2, 2, [](const Inputs &in) -> Outputs
                                    { return {fromFace(createFaceVariable(toMesh(in[0]), toNumber(in[1])))}; }}},
            {"interiorValues", {1, 1, [](const Inputs &in) -> Outputs
                                {
                                    const CellVariable f = toCell(in[0]);
                                    return {fromMatrix(interiorValues(f), interiorShape(f.Domain))};
                                }}},
            {"cellVolume", {1, 1, [](const Inputs &in) -> Outputs
                            { return {fromCell(cellVolume(toMesh(in[0])))}; }}},
            {"domainInt", {1, 1, [](const Inputs &in) -> Outputs
                           { return {fromNumber(domainInt(toCell(in[0])))}; }}},

            {"harmonicMean", meanCommand(&harmonicMean)},
            {"arithmeticMean", meanCommand(&arithmeticMean)},
            {"geometricMean", meanCommand(&geometricMean)},
            {"linearMean", meanCommand(&linearMean)},
            {"gradientTerm", meanCommand(&gradientTerm)},
            {"upwindMean", {2, 2, [](const Inputs &in) -> Outputs
                            { return {fromFace(upwindMean(toCell(in[0]), toFace(in[1])))}; }}},
            {"tvdMean", {2, 3, [](const Inputs &in) -> Outputs
                         { return {fromFace(tvdMean(toCell(in[0]), toFace(in[1]), limiterOf(in)))}; }}},

            {"diffusionTerm", {1, 1, [](const Inputs &in) -> Outputs
                               { return {fromSparse(diffusionTerm(toFace(in[0])))}; }}},
            {"convectionTerm", {1, 1, [](const Inputs &in) -> Outputs
                                { return {fromSparse(convectionTerm(toFace(in[0])))}; }}},
            {"convectionUpwindTerm", {1, 1, [](const Inputs &in) -> Outputs
                                      { return {fromSparse(convectionUpwindTerm(toFace(in[0])))}; }}},
            {"convectionTvdTerm", {2, 3, [](const Inputs &in)
                                   { return fromSystem(convectionTvdTerm(toFace(in[0]), toCell(in[1]), limiterOf(in))); }}},
            {"convectionTvdRHS", {2, 3, [](const Inputs &in) -> Outputs
                                  { return {fromVector(convectionTvdRHS(toFace(in[0]), toCell(in[1]), limiterOf(in)))}; }}},
            {"transientTerm", {2, 3, [](const Inputs &in)
                               {
                                   const CellVariable old = toCell(in[0]);
                                   const double dt = toNumber(in[1]);
                                   if (in.size() > 2 && !mxIsNumeric(in[2]))
                                       return fromSystem(transientTerm(old, dt, toCell(in[2])));
                                   return fromSystem(transientTerm(old, dt, in.size() > 2 ? toNumber(in[2]) : 1.0));
                               }}},
            {"linearSourceTerm", {1, 2, [](const Inputs &in) -> Outputs
                                  { return {fromSparse(in.size() > 1 ? linearSourceTerm(toMesh(in[0]), toNumber(in[1])) : linearSourceTerm(toCell(in[0])))}; }}},
            {"constantSourceTerm", {1, 2, [](const Inputs &in) -> Outputs
                                    { return {fromVector(in.size() > 1 ? constantSourceTerm(toMesh(in[0]), toNumber(in[1])) : constantSourceTerm(toCell(in[0])))}; }}},
            {"gradientCellTerm", {1, 1, [](const Inputs &in) -> Outputs
                                  { return {fromVectorField(gradientCellTerm(toCell(in[0])))}; }}},
            {"divergenceTerm", {1, 1, [](const Inputs &in) -> Outputs
                                { return {fromVector(divergenceTerm(toFace(in[0])))}; }}},
            {"ddtTerm", {4, 4, [](const Inputs &in) -> Outputs
                         { return {fromCell(ddtTerm(toCell(in[0]), toCell(in[1]), toNumber(in[2]), toBoundary(in[3])))}; }}},
            {"RhieChow", {7, 7, [](const Inputs &in) -> Outputs
                          { return {fromFace(RhieChow(toCell(in[0]), toCell(in[1]), toCell(in[2]), toCell(in[3]), toCell(in[4]), toCell(in[5]), toCell(in[6])))}; }}},

            {"solveLinearSystem", {2, any, [](const Inputs &in) -> Outputs
                                   { return {fromVector(solveLinearSystem(toSparse(in[0]), toValues(in[1]), toOptions(in, 2)))}; }}},
            {"solvePDE", {3, any, [](const Inputs &in) -> Outputs
                          { return {fromCell(solvePDE(toMesh(in[0]), toSparse(in[1]), toValues(in[2]), toOptions(in, 3)))}; }}},
            {"PDESolver", {0, any, [](const Inputs &in) -> Outputs
                           {
                               static double last = 0.0;
                               keptSolvers().emplace(last + 1.0, PDESolver(toOptions(in, 0)));
                               mexLock(); // "clear mex" must not remove a solver in use
                               mexAtExit([]
                                         { keptSolvers().clear(); });
                               return {fromNumber(++last)};
                           }}},
            {"PDESolver.delete", {1, 1, [](const Inputs &in) -> Outputs
                                  {
                                      if (keptSolvers().erase(toNumber(in[0])) > 0)
                                          mexUnlock();
                                      return {};
                                  }}},
            {"PDESolver.solveLinearSystem", {3, 3, [](const Inputs &in) -> Outputs
                                             { return {fromVector(toSolver(in[0]).solveLinearSystem(toSparse(in[1]), toValues(in[2])))}; }}},
            {"PDESolver.solvePDE", {4, 4, [](const Inputs &in) -> Outputs
                                    { return {fromCell(toSolver(in[0]).solvePDE(toMesh(in[1]), toSparse(in[2]), toValues(in[3])))}; }}},
            {"PDESolver.analysisCount", {1, 1, [](const Inputs &in) -> Outputs
                                         { return {fromNumber(toSolver(in[0]).analysisCount())}; }}},
            {"PDESolver.factorizationCount", {1, 1, [](const Inputs &in) -> Outputs
                                              { return {fromNumber(toSolver(in[0]).factorizationCount())}; }}},
            {"solveExplicitPDE", {4, 5, [](const Inputs &in) -> Outputs
                                  {
                                      const CellVariable old = toCell(in[0]);
                                      const VectorXd RHS = toValues(in[2]);
                                      const BoundaryCondition BC = toBoundary(in[3]);
                                      return {fromCell(in.size() > 4 ? solveExplicitPDE(old, toNumber(in[1]), RHS, BC, toCell(in[4]))
                                                                     : solveExplicitPDE(old, toNumber(in[1]), RHS, BC))};
                                  }}},
            {"splitCells", {2, 2, [](const Inputs &in)
                            {
                                Outputs out;
                                for (const CellVariable &f : splitCells(toMesh(in[0]), toValues(in[1])))
                                    out.push_back(fromCell(f));
                                return out;
                            }}},
            {"setSolverThreads", {1, 1, [](const Inputs &in) -> Outputs
                                  {
                                      setSolverThreads(static_cast<int>(toNumber(in[0])));
                                      return {};
                                  }}},
            {"usesMatlabSolver", {0, any, [](const Inputs &in) -> Outputs
                                  {
                                      bool yes = false;
                                      toOptions(in, 0, &yes);
                                      return {mxCreateLogicalScalar(yes)};
                                  }}},
            {"hasMKL", {0, 0, [](const Inputs &) -> Outputs
                        { return {mxCreateLogicalScalar(hasMKL())}; }}},
            {"setMKLFolder", {1, 1, [](const Inputs &in) -> Outputs
                              { setMKLFolder(toText(in[0])); return {}; }}},
            {"hasOpenMP", {0, 0, [](const Inputs &) -> Outputs
                           { return {mxCreateLogicalScalar(hasOpenMP())}; }}},

            {"exportVtu", {3, 4, [](const Inputs &in) -> Outputs
                           {
                               const std::string format = in.size() > 3 ? toText(in[3]) : "ascii";
                               if (format != "ascii" && format != "binary")
                                   invalid("the format must be 'ascii' or 'binary'");
                               exportVtu(toMesh(in[0]), toCell(in[1]), toPath(toText(in[2])), format == "binary" ? VtuFormat::Binary : VtuFormat::Ascii);
                               return {};
                           }}},

            {"sw_normalized", numberCommand(&sw_normalized)},
            {"krw", numberCommand(&krw)},
            {"kro", numberCommand(&kro)},
            {"dkrwdsw", numberCommand(&dkrwdsw)},
            {"dkrodsw", numberCommand(&dkrodsw)},
            {"pc_drain", numberCommand(&pc_drain)},
            {"dpc_drain", numberCommand(&dpc_drain)},
            {"pc_imb", numberCommand(&pc_imb)},
            {"dpc_imb", numberCommand(&dpc_imb)},
            {"field2d", {6, 7, [](const Inputs &in) -> Outputs
                         {
                             const double Nx = toNumber(in[0]), Ny = toNumber(in[1]);
                             if (!(Nx >= 1.0 && Ny >= 1.0 && Nx * Ny <= 1e9))
                                 invalid("the numbers of cells must be positive");
                             const MatrixXd k = field2d(static_cast<int>(Nx), static_cast<int>(Ny), toNumber(in[2]), toNumber(in[3]), toNumber(in[4]),
                                                        toNumber(in[5]), in.size() > 6 ? static_cast<unsigned>(toNumber(in[6])) : 1u);
                             return {fromMatrix(k, {k.rows(), k.cols()})};
                         }}},
        };
        return table;
    }

} // namespace

#if defined(_WIN32) && defined(_OPENMP)
/**
 * Keep the OpenMP library loaded until MATLAB has ended. Its threads outlive a solve, so MATLAB would
 * crash when it unloads the library together with this file, on exit or after "clear mex".
 */
static void keepOpenMP()
{
    static bool done = false;
    if (!done)
    {
        for (const char *name : {"vcomp140.dll", "vcomp140d.dll", "libgomp-1.dll"})
        {
            HMODULE library = nullptr;
            GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_PIN, name, &library);
        }
        done = true;
    }
}
#else
static void keepOpenMP() {}
#endif

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    keepOpenMP();
    // mexErrMsgIdAndTxt does not return and skips destructors, so it is called after the C++ objects are gone.
    char error[1024] = "";
    const char *id = "cfvtool:error";
    try
    {
        const Inputs in(prhs + std::min(nrhs, 1), prhs + nrhs);
        const std::string name = nrhs > 0 ? toText(prhs[0]) : "";
        const auto command = commands().find(name);
        if (command == commands().end())
            invalid("cfvtool_mex: unknown function '" + name + "'");
        if (in.size() < command->second.least || in.size() > command->second.most)
            invalid(name + ": wrong number of arguments; see help cfvtool." + name);
        const Outputs out = command->second.run(in);
        if (nlhs > static_cast<int>(std::max<std::size_t>(out.size(), 1)))
            invalid(name + ": too many outputs");
        for (std::size_t i = 0; i < out.size() && i < static_cast<std::size_t>(std::max(nlhs, 1)); ++i)
            plhs[i] = out[i];
    }
    catch (const std::invalid_argument &e)
    {
        id = "cfvtool:invalidArgument";
        std::snprintf(error, sizeof error, "%s", e.what());
    }
    catch (const std::exception &e)
    {
        std::snprintf(error, sizeof error, "%s", e.what());
    }
    if (error[0] != '\0')
    {
        mexErrMsgIdAndTxt(id, "%s", error);
    }
}
