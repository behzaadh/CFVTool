/**
 * @file cfvtool4py.cpp
 * @brief Python module. Function names are those of the C++ library; fields are NumPy arrays.
 */

#include "../common.hpp"

#ifdef CFVTOOL_ENABLE_FLUID_PROPERTIES
#include "physics/FluidProperties.hpp"
#include "physics/SteamTables.hpp"
#endif

#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <functional>
#include <optional>

namespace py = pybind11;
using namespace pybind11::literals;
using namespace CFVTool;
using namespace CFVTool::interfaces;

namespace
{

    using Array = py::array_t<double, py::array::f_style | py::array::forcecast>;
    using NoGil = py::call_guard<py::gil_scoped_release>; // other Python threads run during a solve

    /** NumPy array that shares its memory with \p values. \p owner keeps the memory alive. */
    py::array view(MatrixXd &values, const Shape &shape, py::handle owner)
    {
        std::vector<py::ssize_t> strides;
        py::ssize_t step = sizeof(double);
        for (Index n : shape)
        {
            strides.push_back(step);
            step *= n;
        }
        return py::array(py::dtype::of<double>(), std::vector<py::ssize_t>(shape.begin(), shape.end()), strides,
                         values.data(), owner);
    }

    /** `target[...] = value`, with the broadcasting rules and the error messages of NumPy. */
    void assign(const py::array &target, const py::object &value)
    {
        target.attr("__setitem__")(py::ellipsis(), value);
    }

    bool hasShape(const Array &values, const Shape &shape)
    {
        return values.ndim() == static_cast<py::ssize_t>(shape.size()) && std::equal(shape.begin(), shape.end(), values.shape());
    }

    CellVariable cellVariable(const MeshStructure &mesh, const Array &values, const BoundaryCondition *BC)
    {
        if (values.size() == 1)
        {
            return createCellVariable(mesh, *values.data(), BC);
        }
        const Shape interior = interiorShape(mesh), padded = cellShape(mesh);
        for (const Shape &shape : {interior, padded})
        {
            if (hasShape(values, shape))
            {
                // The library stores a 3D cell field as one column.
                const Index rows = shape.size() == 3 ? values.size() : shape[0];
                return createCellVariable(mesh, Eigen::Map<const MatrixXd>(values.data(), rows, values.size() / rows), BC);
            }
        }
        const auto text = [](const Shape &shape)
        { return py::str(py::tuple(py::cast(shape))).cast<std::string>(); };
        throw std::invalid_argument("createCellVariable: the values need the shape " + text(interior) +
                                    ", or " + text(padded) + " with ghost cells");
    }

    // ---- Fields ---------------------------------------------------------------------------------

    /** Components of a field with the shape that Python sees. */
    std::vector<std::pair<MatrixXd *, Shape>> parts(CellVariable &f) { return {{&f.Value, cellShape(f.Domain)}}; }
    std::vector<std::pair<MatrixXd *, Shape>> parts(FaceVariable &f)
    {
        return {{&f.Xvalue, faceShape(f.Domain, 0)}, {&f.Yvalue, faceShape(f.Domain, 1)}, {&f.Zvalue, faceShape(f.Domain, 2)}};
    }
    std::vector<std::pair<MatrixXd *, Shape>> parts(CellVector &f)
    {
        const Shape shape = interiorShape(f.Domain);
        const Shape none = {0};
        return {{&f.Xvalue, shape}, {&f.Yvalue, shape.size() > 1 ? shape : none}, {&f.Zvalue, shape.size() > 2 ? shape : none}};
    }

    template <typename Field>
    void component(py::class_<Field> &c, const char *name, std::size_t index, const char *doc)
    {
        const auto get = [index](py::object self)
        {
            const auto part = parts(self.cast<Field &>())[index];
            return view(*part.first, part.second, self);
        };
        c.def_property(
            name, get, [get](py::object self, const py::object &value)
            { assign(get(self), value); }, doc);
    }

    template <typename Field, typename Operation>
    void binary(py::class_<Field> &c, const char *name, const char *reflected, Operation f)
    {
        c.def(name, [f](const Field &a, const Field &b) -> Field
              { return f(a, b); }, py::is_operator());
        c.def(name, [f](const Field &a, double b) -> Field
              { return f(a, b); }, py::is_operator());
        if (reflected)
        {
            c.def(reflected, [f](const Field &b, double a) -> Field
                  { return f(a, b); }, py::is_operator());
        }
    }

    template <typename Field>
    void operators(py::class_<Field> &c)
    {
        // clang-format off
        binary(c, "__add__", "__radd__", [](const auto &a, const auto &b) { return a + b; });
        binary(c, "__sub__", "__rsub__", [](const auto &a, const auto &b) { return a - b; });
        binary(c, "__mul__", "__rmul__", [](const auto &a, const auto &b) { return a * b; });
        binary(c, "__truediv__", "__rtruediv__", [](const auto &a, const auto &b) { return a / b; });
        binary(c, "__pow__", "__rpow__", [](const auto &a, const auto &b) { return pow(a, b); });
        binary(c, "__and__", "__rand__", [](const auto &a, const auto &b) { return a & b; });
        binary(c, "__or__", "__ror__", [](const auto &a, const auto &b) { return a | b; });
        binary(c, "__gt__", nullptr, [](const auto &a, const auto &b) { return a > b; });
        binary(c, "__ge__", nullptr, [](const auto &a, const auto &b) { return a >= b; });
        binary(c, "__lt__", nullptr, [](const auto &a, const auto &b) { return a < b; });
        binary(c, "__le__", nullptr, [](const auto &a, const auto &b) { return a <= b; });
        binary(c, "__eq__", nullptr, [](const auto &a, const auto &b) { return a == b; });
        binary(c, "__ne__", nullptr, [](const auto &a, const auto &b) { return a != b; });
        c.def("__neg__", [](const Field &a) { return -a; });
        c.def("__pos__", [](const Field &a) { return a; });
        c.def("__abs__", [](const Field &a) { return abs(a); });
        c.def("__invert__", [](const Field &a) { return !a; });
        c.def("copy", [](const Field &a) { return a; }, "Independent copy.");
        // clang-format on
        c.def_readonly("domain", &Field::Domain, "Mesh of the field.");
        c.attr("__array_ufunc__") = py::none(); // NumPy numbers leave `number * field` to the field
        c.attr("__hash__") = py::none();
    }

    /** `f` applied to the arrays of one or more fields; other arguments are passed on unchanged. */
    template <typename Field>
    Field evaluate(const py::function &f, const py::args &args)
    {
        std::optional<Field> result;
        for (const py::handle arg : args)
        {
            if (py::isinstance<Field>(arg) && !result)
                result = arg.cast<const Field &>();
        }
        if (!result)
        {
            throw py::type_error("at least one argument must be a field of the right type");
        }
        const py::object owner = py::cast(&*result, py::return_value_policy::reference);
        const auto targets = parts(*result);
        for (std::size_t c = 0; c < targets.size(); ++c)
        {
            if (targets[c].first->size() == 0)
                continue;
            py::list values;
            for (const py::handle arg : args)
            {
                if (py::isinstance<Field>(arg))
                {
                    const auto part = parts(arg.cast<Field &>())[c];
                    values.append(view(*part.first, part.second, arg));
                }
                else
                {
                    values.append(arg);
                }
            }
            assign(view(*targets[c].first, targets[c].second, owner), f(*py::tuple(values)));
        }
        return *result;
    }

    FaceVariable faceVariable(const MeshStructure &mesh, const std::vector<py::object> &values)
    {
        FaceVariable f = createFaceVariable(mesh, 0.0);
        const auto targets = parts(f);
        const py::object owner = py::cast(&f, py::return_value_policy::reference);
        for (std::size_t c = 0; c < interiorShape(mesh).size(); ++c)
        {
            assign(view(*targets[c].first, targets[c].second, owner), values[c]);
        }
        return f;
    }

    template <typename Field>
    std::string describe(const char *name, const Field &f)
    {
        std::string text = std::string(name) + " on " + std::to_string(f.Domain.Dims[0]);
        for (int axis = 1; axis < rankOf(f.Domain.Dimension); ++axis)
            text += " x " + std::to_string(f.Domain.Dims[axis]);
        return "<" + text + " cells>";
    }

    // ---- Parts of the module --------------------------------------------------------------------

    template <typename Coordinates>
    void bindCoordinates(py::module_ &m, const char *name)
    {
        py::class_<Coordinates>(m, name)
            .def_readonly("x", &Coordinates::X)
            .def_readonly("y", &Coordinates::Y)
            .def_readonly("z", &Coordinates::Z);
    }

    void bindMesh(py::module_ &m)
    {
        bindCoordinates<CellSize>(m, "CellSize");
        bindCoordinates<CellCenters>(m, "CellCenters");
        bindCoordinates<FaceCenters>(m, "FaceCenters");
        py::class_<MeshStructure>(m, "MeshStructure", "Structured mesh. Make one with createMesh1D, createMesh2D, ...")
            .def_readonly("dimension", &MeshStructure::Dimension, "Geometry tag, for example 2.8 for createMeshRadial2D.")
            .def_property_readonly("dims", [](const MeshStructure &mesh)
                                   { return py::tuple(py::cast(interiorShape(mesh))); }, "Number of cells along each axis.")
            .def_readonly("cellsize", &MeshStructure::Cellsize, "Cell widths, with ghost cells: x, y, z.")
            .def_readonly("cellcenters", &MeshStructure::Cellcenters, "Positions of the cell centres: x, y, z.")
            .def_readonly("facecenters", &MeshStructure::Facecenters, "Positions of the faces: x, y, z.")
            .def("__repr__", [](const MeshStructure &mesh)
                 { return describe("MeshStructure", CellVariable(mesh, MatrixXd())); });

        const auto mesh1 = [&m](const char *name, double tag)
        {
            m.def(name, [tag](double n, double L)
                  { return uniformMesh(tag, {n}, {L}); }, "N"_a, "L"_a, "Equal cells: number of cells and length.");
            m.def(name, [tag](const VectorXd &x)
                  { return meshFromFaces(tag, {x}); }, "faces"_a, "Mesh from the positions of the faces.");
        };
        const auto mesh2 = [&m](const char *name, double tag)
        {
            m.def(name, [tag](double n1, double n2, double L1, double L2)
                  { return uniformMesh(tag, {n1, n2}, {L1, L2}); }, "N1"_a, "N2"_a, "L1"_a, "L2"_a, "Equal cells: numbers of cells and lengths.");
            m.def(name, [tag](const VectorXd &a, const VectorXd &b)
                  { return meshFromFaces(tag, {a, b}); }, "faces1"_a, "faces2"_a, "Mesh from the positions of the faces.");
        };
        const auto mesh3 = [&m](const char *name, double tag)
        {
            m.def(name, [tag](double n1, double n2, double n3, double L1, double L2, double L3)
                  { return uniformMesh(tag, {n1, n2, n3}, {L1, L2, L3}); }, "N1"_a, "N2"_a, "N3"_a, "L1"_a, "L2"_a, "L3"_a, "Equal cells: numbers of cells and lengths.");
            m.def(name, [tag](const VectorXd &a, const VectorXd &b, const VectorXd &c)
                  { return meshFromFaces(tag, {a, b, c}); }, "faces1"_a, "faces2"_a, "faces3"_a, "Mesh from the positions of the faces.");
        };
        mesh1("createMesh1D", eCartesian_1D);
        mesh1("createMeshCylindrical1D", eCylindrical_1D);
        mesh1("createMeshSpherical1D", eSpherical_1D);
        mesh2("createMesh2D", eCartesian_2D);
        mesh2("createMeshCylindrical2D", eCylindrical_2D);
        mesh2("createMeshRadial2D", eRadial_2D);
        mesh3("createMesh3D", eCartesian_3D);
        mesh3("createMeshCylindrical3D", eCylindrical_3D);
        mesh3("createMeshSpherical3D", eSpherical_3D);
    }

    void bindBoundary(py::module_ &m)
    {
        py::class_<sBC> side(m, "BoundarySide", "One side of the domain: a * dphi/dx + b * phi = c, one value per face. "
                                                "The derivative follows the axis of the side (x, y or z), not the outward normal.");
        const auto coefficient = [&side](const char *name, MatrixXd sBC::*member)
        {
            const auto get = [member](py::object self)
            {
                MatrixXd &values = self.cast<sBC &>().*member;
                return view(values, values.cols() == 1 ? Shape{values.rows()} : Shape{values.rows(), values.cols()}, self);
            };
            side.def_property(name, get, [get](py::object self, const py::object &value)
                              { assign(get(self), value); });
        };
        coefficient("a", &sBC::A);
        coefficient("b", &sBC::B);
        coefficient("c", &sBC::C);
        side.def_readwrite("periodic", &sBC::Periodic);

        py::class_<BoundaryCondition>(m, "BoundaryCondition", "Boundary conditions of a mesh. Make one with createBC.")
            .def_readonly("domain", &BoundaryCondition::Domain)
            .def_readonly("left", &BoundaryCondition::Left)
            .def_readonly("right", &BoundaryCondition::Right)
            .def_readonly("bottom", &BoundaryCondition::Bottom)
            .def_readonly("top", &BoundaryCondition::Top)
            .def_readonly("back", &BoundaryCondition::Back)
            .def_readonly("front", &BoundaryCondition::Front);
        m.def("createBC", &createBC, "mesh"_a, "Zero gradient on every side. Change it with, for example, bc.left.a = 0; bc.left.b = 1; bc.left.c = 5.");
        m.def("boundaryCondition", &boundaryCondition, "BC"_a, "Matrix and right-hand side of the boundary conditions.");
    }

    void bindFields(py::module_ &m)
    {
        py::class_<CellVariable> cell(m, "CellVariable", "One value per cell, with ghost cells around the domain.");
        cell.def(py::init(&cellVariable), "mesh"_a, "value"_a, "BC"_a = nullptr, "Same as createCellVariable.");
        component(cell, "value", 0, "Values with ghost cells, shape (Nx+2, Ny+2, Nz+2). Changes act on the field.");
        cell.def_property_readonly("interior", [](const CellVariable &phi)
                                   {
                                       MatrixXd values = interiorValues(phi);
                                       return view(values, interiorShape(phi.Domain), py::handle()); // no owner: NumPy copies
                                   },
                                   "Copy of the values without ghost cells, shape (Nx, Ny, Nz).");
        cell.def("__repr__", [](const CellVariable &f)
                 { return describe("CellVariable", f); });
        operators(cell);

        py::class_<FaceVariable> face(m, "FaceVariable", "One value per face.");
        face.def(py::init([](const MeshStructure &mesh, py::object x, py::object y, py::object z)
                          { return faceVariable(mesh, {x, y, z}); }),
                 "mesh"_a, "xvalue"_a, "yvalue"_a = 0.0, "zvalue"_a = 0.0);
        component(face, "xvalue", 0, "Faces normal to the first axis, shape (Nx+1, Ny, Nz).");
        component(face, "yvalue", 1, "Faces normal to the second axis, shape (Nx, Ny+1, Nz).");
        component(face, "zvalue", 2, "Faces normal to the third axis, shape (Nx, Ny, Nz+1).");
        face.def("__repr__", [](const FaceVariable &f)
                 { return describe("FaceVariable", f); });
        operators(face);

        py::class_<CellVector> vector(m, "CellVector", "One vector per cell, without ghost cells.");
        component(vector, "xvalue", 0, "First component, shape (Nx, Ny, Nz).");
        component(vector, "yvalue", 1, "Second component.");
        component(vector, "zvalue", 2, "Third component.");
        vector.def("__repr__", [](const CellVector &f)
                   { return describe("CellVector", f); });
        operators(vector);

        m.def("createCellVariable", &cellVariable, "mesh"_a, "value"_a, "BC"_a = nullptr,
              "Cell field from a number or an array without ghost cells. BC sets the ghost cells (default: zero gradient).");
        m.def("createFaceVariable", [](const MeshStructure &mesh, double value)
              { return createFaceVariable(mesh, value); }, "mesh"_a, "value"_a, "Face field with the same value everywhere.");
        m.def("createCellVector", &createCellVector, "mesh"_a, "x"_a, "y"_a = 0.0, "z"_a = 0.0);
        m.def("celleval", &evaluate<CellVariable>, "f"_a, "f(a, b, ...) for cell fields. f receives NumPy arrays: celleval(np.exp, phi).");
        m.def("funceval", &evaluate<FaceVariable>, "f"_a, "f(a, b, ...) for face fields. f receives NumPy arrays.");
        m.def("harmonicMean", &harmonicMean, "phi"_a, "Harmonic average on the faces, for diffusion coefficients.");
        m.def("arithmeticMean", &arithmeticMean, "phi"_a, "Average on the faces, weighted with the cell size.");
        m.def("geometricMean", &geometricMean, "phi"_a, "Geometric average on the faces.");
        m.def("linearMean", &linearMean, "phi"_a, "Linear interpolation to the faces.");
        m.def("upwindMean", &upwindMean, "phi"_a, "u"_a, "Value of the upstream cell on the faces.");
        m.def("tvdMean", &tvdMean, "phi"_a, "u"_a, "limiter"_a = "SUPERBEE", "Face values with a flux limiter.");
        m.def("cellVolume", &cellVolume, "mesh"_a, "Volume of every cell.");
        m.def("domainInt", &domainInt, "phi"_a, "Integral over the domain.");
    }

    void bindTerms(py::module_ &m)
    {
        m.def("diffusionTerm", &diffusionTerm, "D"_a, "Matrix of div(D grad phi). In an equation it usually has a minus sign.");
        m.def("convectionTerm", &convectionTerm, "u"_a, "Matrix of div(u phi), central differences.");
        m.def("convectionUpwindTerm", &convectionUpwindTerm, "u"_a, "Matrix of div(u phi), upwind.");
        m.def("convectionTvdTerm", &convectionTvdTerm, "u"_a, "phi"_a, "limiter"_a = "SUPERBEE", "Matrix and right-hand side of div(u phi) with a flux limiter.");
        m.def("convectionTvdRHS", &convectionTvdRHS, "u"_a, "phi"_a, "limiter"_a = "SUPERBEE", "Right-hand side of convectionTvdTerm.");
        m.def("transientTerm", py::overload_cast<const CellVariable &, double, double>(&transientTerm), "phi_old"_a, "dt"_a, "alfa"_a = 1.0,
              "Matrix and right-hand side of alfa * dphi/dt.");
        m.def("transientTerm", py::overload_cast<const CellVariable &, double, const CellVariable &>(&transientTerm), "phi_old"_a, "dt"_a, "alfa"_a);
        m.def("linearSourceTerm", py::overload_cast<const CellVariable &>(&linearSourceTerm), "k"_a, "Matrix of k * phi.");
        m.def("linearSourceTerm", py::overload_cast<const MeshStructure &, double>(&linearSourceTerm), "mesh"_a, "k"_a);
        m.def("constantSourceTerm", py::overload_cast<const CellVariable &>(&constantSourceTerm), "s"_a, "Right-hand side of a source s.");
        m.def("constantSourceTerm", py::overload_cast<const MeshStructure &, double>(&constantSourceTerm), "mesh"_a, "s"_a);
        m.def("gradientTerm", &gradientTerm, "phi"_a, "Gradient on the faces.");
        m.def("gradientCellTerm", &gradientCellTerm, "phi"_a, "Gradient in the cells.");
        m.def("divergenceTerm", &divergenceTerm, "F"_a, "Divergence of a flux, as a right-hand side.");
        m.def("ddtTerm", &ddtTerm, "phi"_a, "phi_old"_a, "dt"_a, "BC"_a, "(phi - phi_old) / dt.");
        m.def("RhieChow", &RhieChow, "U"_a, "V"_a, "U_aP"_a, "V_aP"_a, "P"_a, "dPdx"_a, "dPdy"_a, "Face velocities without pressure oscillations.");
    }

    void bindSolvers(py::module_ &m)
    {
        py::enum_<LinearSolver>(m, "LinearSolver").value("Direct", LinearSolver::Direct).value("Iterative", LinearSolver::Iterative);
        py::enum_<SolverLibrary>(m, "SolverLibrary")
            .value("Automatic", SolverLibrary::Automatic)
            .value("Eigen", SolverLibrary::Eigen)
            .value("MKL", SolverLibrary::MKL);
        py::enum_<Preconditioner>(m, "Preconditioner").value("ILUT", Preconditioner::ILUT).value("Diagonal", Preconditioner::Diagonal);

        const SolverOptions d;
        py::class_<SolverOptions>(m, "SolverOptions", "Choice of the linear solver.")
            .def(py::init([](LinearSolver solver, SolverLibrary library, Preconditioner preconditioner, double tolerance,
                             int maxIterations, double dropTolerance, int fillFactor, int restart)
                          {
                              SolverOptions options;
                              options.solver = solver;
                              options.library = library;
                              options.preconditioner = preconditioner;
                              options.tolerance = tolerance;
                              options.maxIterations = maxIterations;
                              options.dropTolerance = dropTolerance;
                              options.fillFactor = fillFactor;
                              options.restart = restart;
                              return options; }),
                 py::kw_only(), "solver"_a = d.solver, "library"_a = d.library, "preconditioner"_a = d.preconditioner,
                 "tolerance"_a = d.tolerance, "maxIterations"_a = d.maxIterations, "dropTolerance"_a = d.dropTolerance,
                 "fillFactor"_a = d.fillFactor, "restart"_a = d.restart)
            .def_readwrite("solver", &SolverOptions::solver)
            .def_readwrite("library", &SolverOptions::library)
            .def_readwrite("preconditioner", &SolverOptions::preconditioner)
            .def_readwrite("tolerance", &SolverOptions::tolerance)
            .def_readwrite("maxIterations", &SolverOptions::maxIterations)
            .def_readwrite("dropTolerance", &SolverOptions::dropTolerance)
            .def_readwrite("fillFactor", &SolverOptions::fillFactor)
            .def_readwrite("restart", &SolverOptions::restart);
        m.def("hasMKL", &hasMKL, "True if Intel oneMKL was found. `pip install cfvtool4py[mkl]` installs it.");
        m.def("setMKLFolder", &setMKLFolder, "folder"_a, "Folder of the library mkl_rt of Intel oneMKL, if it is in an unusual place. Call it before the first solver.");
        m.def("hasOpenMP", &hasOpenMP, "True if the module is built with OpenMP.");
        m.def("setSolverThreads", &setSolverThreads, "threads"_a, "Number of threads of the linear solvers.");

        m.def("solveLinearSystem", &solveLinearSystem, "M"_a, "RHS"_a, "options"_a = SolverOptions(), NoGil(), "Solve M x = RHS.");
        m.def("solvePDE", &solvePDE, "mesh"_a, "M"_a, "RHS"_a, "options"_a = SolverOptions(), NoGil(), "Solve M phi = RHS and return phi as a cell field.");
        py::class_<PDESolver>(m, "PDESolver",
                              "Solver to keep during a simulation, one for each equation: solver = PDESolver(options), then\n"
                              "phi = solver.solvePDE(mesh, M, RHS) in every time step. The direct solvers then factorize a matrix only\n"
                              "if it has changed, and the one of MKL analyses the positions of the nonzero entries only once.\n"
                              "Do not use one solver in two threads at the same time.")
            .def(py::init<const SolverOptions &>(), "options"_a = SolverOptions())
            .def("solveLinearSystem", &PDESolver::solveLinearSystem, "M"_a, "RHS"_a, NoGil(), "Solve M x = RHS.")
            .def("solvePDE", &PDESolver::solvePDE, "mesh"_a, "M"_a, "RHS"_a, NoGil(), "Solve M phi = RHS and return phi as a cell field.")
            .def("solveBlockPDE", &PDESolver::solveBlockPDE, "mesh"_a, "M"_a, "RHS"_a, NoGil(), "Solve coupled equations; returns one cell field per unknown.")
            .def_property_readonly("analysisCount", &PDESolver::analysisCount, "How often PARDISO has analysed a matrix; 0 for the other solvers.")
            .def_property_readonly("factorizationCount", &PDESolver::factorizationCount, "How often a direct solver has factorized a matrix; 0 for the iterative solvers.");
        m.def("solveExplicitPDE", py::overload_cast<const CellVariable &, double, const VectorXd &, const BoundaryCondition &>(&solveExplicitPDE),
              "phi_old"_a, "dt"_a, "RHS"_a, "BC"_a, "Explicit step: phi_old + dt * RHS, or phi_old + dt * RHS / alfa.");
        m.def("solveExplicitPDE", py::overload_cast<const CellVariable &, double, const VectorXd &, const BoundaryCondition &, const CellVariable &>(&solveExplicitPDE),
              "phi_old"_a, "dt"_a, "RHS"_a, "BC"_a, "alfa"_a);

        m.def("blockMatrix", [](const std::vector<std::vector<std::optional<SpMat>>> &blocks)
              {
                  std::vector<std::vector<SpMat>> rows;
                  for (const auto &row : blocks)
                  {
                      rows.emplace_back();
                      for (const auto &block : row)
                          rows.back().push_back(block.value_or(SpMat()));
                  }
                  return blockMatrix(rows); }, "blocks"_a, "Join matrices: blockMatrix([[M11, M12], [None, M22]]). None is a zero block.");
        m.def("blockVector", &blockVector, "parts"_a, "Join right-hand sides.");
        m.def("splitCells", &splitCells, "mesh"_a, "x"_a, "Split a solution into one cell field per unknown.");
        m.def("solveBlockPDE", &solveBlockPDE, "mesh"_a, "M"_a, "RHS"_a, "options"_a = SolverOptions(), NoGil(), "Solve coupled equations; returns one cell field per unknown.");
    }

    void bindPhysics(py::module_ &m)
    {
        m.def("sw_normalized", py::vectorize(&sw_normalized), "sw"_a, "swc"_a, "sor"_a, "Normalized water saturation.");
        m.def("krw", py::vectorize(&krw), "sw"_a, "krw0"_a, "sor"_a, "swc"_a, "nw"_a, "Relative permeability of water.");
        m.def("kro", py::vectorize(&kro), "sw"_a, "kro0"_a, "sor"_a, "swc"_a, "no"_a, "Relative permeability of oil.");
        m.def("dkrwdsw", py::vectorize(&dkrwdsw), "sw"_a, "krw0"_a, "sor"_a, "swc"_a, "nw"_a);
        m.def("dkrodsw", py::vectorize(&dkrodsw), "sw"_a, "kro0"_a, "sor"_a, "swc"_a, "no"_a);
        m.def("pc_drain", py::vectorize(&pc_drain), "sw"_a, "pce"_a, "swc"_a, "labda"_a, "pc_max"_a = 1.0e7, "Capillary pressure during drainage.");
        m.def("dpc_drain", py::vectorize(&dpc_drain), "sw"_a, "pce"_a, "swc"_a, "labda"_a, "pc_max"_a = 1.0e7);
        m.def("pc_imb", py::vectorize(&pc_imb), "sw"_a, "pce"_a, "swc"_a, "sor"_a, "teta"_a, "labda"_a, "b"_a, "pc_max"_a = 1.0e7, "Capillary pressure during imbibition.");
        m.def("dpc_imb", py::vectorize(&dpc_imb), "sw"_a, "pce"_a, "swc"_a, "sor"_a, "teta"_a, "labda"_a, "b"_a, "pc_max"_a = 1.0e7);
        m.def("sw_zero_pc_imb", py::vectorize(&sw_zero_pc_imb), "swc"_a, "sor"_a, "teta"_a, "labda"_a, "b"_a);
        m.def("field2d", py::overload_cast<int, int, double, double, double, double, unsigned>(&field2d),
              "Nx"_a, "Ny"_a, "k_avg"_a, "V_dp"_a, "clx"_a, "cly"_a, "seed"_a = 1u, "Random permeability field.");
        m.def("field2d", py::overload_cast<const MatrixXd &, double, double, double, double>(&field2d),
              "normal"_a, "k_avg"_a, "V_dp"_a, "clx"_a, "cly"_a);
    }

#ifdef CFVTOOL_ENABLE_FLUID_PROPERTIES
    void bindFluids(py::module_ &m)
    {
        py::enum_<CO2Phase>(m, "CO2Phase").value("Stable", CO2Phase::Stable).value("Vapour", CO2Phase::Vapour).value("Liquid", CO2Phase::Liquid);
        m.def("CO2GasDensity", py::vectorize(&CO2GasDensity), "T"_a, "p"_a, "Molar density [mol/m^3].");
        m.def("V_given_TPN", &V_given_TPN, "T"_a, "P"_a, "N"_a = 1.0, "phase"_a = CO2Phase::Stable, "Volume of N mol CO2 [m^3].");
        m.def("P_given_TVN", py::vectorize(&P_given_TVN), "T"_a, "V"_a, "N"_a = 1.0, "Pressure [Pa].");
        m.def("h_given_TVN", py::vectorize(&h_given_TVN), "T"_a, "V"_a, "N"_a = 1.0, "Molar enthalpy [J/mol].");
        m.def("T_given_hP", py::vectorize(&T_given_hP), "h"_a, "P"_a, "Temperature [K].");
        m.def("DuanSun", [](double T, double p, double m_salt)
              { const auto r = DuanSun(T, p, m_salt); return py::make_tuple(r.m_CO2, r.y_CO2); }, "T"_a, "p"_a, "m_salt"_a = 0.0, "Solubility of CO2: (m_CO2, y_CO2).");
        m.def("DuanLiquidDensity", [](double T, double p, double x_CO2, double x_salt)
              { const auto r = DuanLiquidDensity(T, p, x_CO2, x_salt); return py::make_tuple(r.rho, r.rho_brine); }, "T"_a, "p"_a, "x_CO2"_a, "x_salt"_a = 0.0, "Density with and without CO2: (rho, rho_brine).");
        m.def("ViscosityCO2brine", [](double T, double p, double x_CO2, double m_salt)
              { const auto r = ViscosityCO2brine(T, p, x_CO2, m_salt); return py::make_tuple(r.mu, r.mu_water, r.mu_brine); }, "T"_a, "p"_a, "x_CO2"_a, "m_salt"_a, "Viscosities: (mu, mu_water, mu_brine).");
        m.def("ViscosityCO2Water", [](double T, double p, double x_CO2)
              { const auto r = ViscosityCO2Water(T, p, x_CO2); return py::make_tuple(r.mu, r.mu_water, r.mu_brine); }, "T"_a, "p"_a, "x_CO2"_a, "Viscosities: (mu, mu_water, mu_brine).");
        m.def("JacobsenStewart_N2", py::vectorize(&JacobsenStewart_N2), "p"_a, "T"_a, "Density of nitrogen.");
        m.def("N2viscosity", py::vectorize(&N2viscosity), "p"_a, "T"_a, "Viscosity of nitrogen [Pa.s].");

        py::module_ steam = m.def_submodule("IF97", "Water and steam. Pressure in MPa, temperature in K, enthalpy in kJ/kg.");
        steam.def("psat_T", py::vectorize(&IF97::psat_T), "T"_a, "Saturation pressure [MPa] at temperature T [K].");
        steam.def("Tsat_p", py::vectorize(&IF97::Tsat_p), "p"_a, "Saturation temperature [K] at pressure p [MPa].");
        steam.def("dTsatdpsat_p", py::vectorize(&IF97::dTsatdpsat_p), "p"_a, "Slope of the saturation line [K/MPa].");
        steam.def("v_pT", py::vectorize(&IF97::v_pT), "p"_a, "T"_a, "Specific volume [m^3/kg]; the density is its inverse.");
        steam.def("h_pT", py::vectorize(&IF97::h_pT), "p"_a, "T"_a, "Specific enthalpy [kJ/kg].");
        steam.def("mu_pT", py::vectorize(&IF97::mu_pT), "p"_a, "T"_a, "Dynamic viscosity [Pa.s] (IAPWS 2008, without the critical enhancement).");
        steam.def("k_pT", py::vectorize(&IF97::k_pT), "p"_a, "T"_a, "Thermal conductivity [W/m/K] (IAPWS 1985, revised 2008, industrial equation).");
        steam.def("T_ph", py::vectorize(&IF97::T_ph), "p"_a, "h"_a, "Temperature [K].");
        steam.def("v_ph", py::vectorize(&IF97::v_ph), "p"_a, "h"_a, "Specific volume [m^3/kg].");
        steam.def("cp_ph", py::vectorize(&IF97::cp_ph), "p"_a, "h"_a, "Isobaric heat capacity [kJ/kg/K]; infinite for a mixture of liquid and vapour.");
        steam.def("mu_ph", py::vectorize(&IF97::mu_ph), "p"_a, "h"_a, "Dynamic viscosity [Pa.s], evaluated at the mixture density inside the two-phase region.");
        steam.def("k_ph", py::vectorize(&IF97::k_ph), "p"_a, "h"_a, "Thermal conductivity [W/m/K], evaluated at the mixture density inside the two-phase region.");
        steam.def("dvdp_ph", py::vectorize(&IF97::dvdp_ph), "p"_a, "h"_a, "Derivative of v with respect to p at constant h [m^3/kg/MPa].");
        steam.def("dvdh_ph", py::vectorize(&IF97::dvdh_ph), "p"_a, "h"_a, "Derivative of v with respect to h at constant p [m^3/kJ].");
        steam.def("dTdp_ph", py::vectorize(&IF97::dTdp_ph), "p"_a, "h"_a, "Derivative of T with respect to p at constant h [K/MPa].");
        steam.def("dmudp_ph", py::vectorize(&IF97::dmudp_ph), "p"_a, "h"_a, "Derivative of the viscosity with respect to p at constant h [Pa.s/MPa].");
        steam.def("dmudh_ph", py::vectorize(&IF97::dmudh_ph), "p"_a, "h"_a, "Derivative of the viscosity with respect to h at constant p [Pa.s/(kJ/kg)].");
        steam.def("vL_p", py::vectorize(&IF97::vL_p), "p"_a, "Specific volume of saturated liquid [m^3/kg].");
        steam.def("vV_p", py::vectorize(&IF97::vV_p), "p"_a, "Specific volume of saturated vapour [m^3/kg].");
        steam.def("hL_p", py::vectorize(&IF97::hL_p), "p"_a, "Enthalpy of saturated liquid [kJ/kg].");
        steam.def("hV_p", py::vectorize(&IF97::hV_p), "p"_a, "Enthalpy of saturated vapour [kJ/kg].");
        steam.def("dhLdp_p", py::vectorize(&IF97::dhLdp_p), "p"_a, "Derivative of `hL_p` along the saturation line [kJ/kg/MPa].");
        steam.def("dhVdp_p", py::vectorize(&IF97::dhVdp_p), "p"_a, "Derivative of `hV_p` along the saturation line [kJ/kg/MPa].");
    }
#endif

    void bindOutput(py::module_ &m)
    {
        py::enum_<VtuFormat>(m, "VtuFormat").value("Ascii", VtuFormat::Ascii).value("Binary", VtuFormat::Binary);
        m.def("exportVtu", [](const MeshStructure &mesh, const CellVariable &field, const std::string &path, VtuFormat format)
              { exportVtu(mesh, field, toPath(path), format); }, "mesh"_a, "field"_a, "path"_a, "format"_a = VtuFormat::Ascii, "Write one field for ParaView.");
        py::class_<VtuWriter>(m, "VtuWriter", "Writes several fields to one file: writeGrid, writeCellScalar, close.")
            .def(py::init([](const std::string &filename, VtuFormat format)
                          { return std::make_unique<VtuWriter>(toPath(filename), format); }),
                 "filename"_a, "format"_a = VtuFormat::Ascii)
            .def("writeGrid", &VtuWriter::writeGrid, "mesh"_a)
            .def("writeCellScalar", &VtuWriter::writeCellScalar, "name"_a, "field"_a)
            .def("close", &VtuWriter::close);
    }

} // namespace

PYBIND11_MODULE(_cfvtool4py, m)
{
    m.doc() = "Finite-volume operators and solvers of CFVTool";
    m.attr("__version__") = CFVTOOL_VERSION;
    bindMesh(m);
    bindBoundary(m);
    bindFields(m);
    bindTerms(m);
    bindSolvers(m);
    bindPhysics(m);
#ifdef CFVTOOL_ENABLE_FLUID_PROPERTIES
    bindFluids(m);
#endif
    bindOutput(m);
}
