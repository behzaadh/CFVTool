# Tests the Python module. PYTHONPATH must contain the folder <build folder>/python.
import gc
import math
import os
import tempfile
import unittest

import numpy as np
import scipy.sparse as sp

import cfvtool4py as cfv

MESHES = {
    "1D": cfv.createMesh1D(7, 2.0),
    "cylindrical 1D": cfv.createMeshCylindrical1D(np.array([1.0, 1.5, 2.5, 3.0])),
    "spherical 1D": cfv.createMeshSpherical1D(6, 1.0),
    "2D": cfv.createMesh2D(4, 5, 1.0, 2.0),
    "cylindrical 2D": cfv.createMeshCylindrical2D(4, 5, 1.0, 2.0),
    "radial 2D": cfv.createMeshRadial2D(4, 5, 1.0, math.pi),
    "3D": cfv.createMesh3D(3, 4, 5, 1.0, 2.0, 3.0),
    "cylindrical 3D": cfv.createMeshCylindrical3D(3, 4, 5, 1.0, math.pi, 3.0),
    "spherical 3D": cfv.createMeshSpherical3D(np.linspace(1, 2, 4), np.linspace(0.5, 1.5, 5), np.linspace(0, 1, 6)),
}


def fixed(side, value):
    side.a, side.b, side.c = 0, 1, value


def poisson(mesh, **options):
    bc = cfv.createBC(mesh)
    fixed(bc.left, 1)
    fixed(bc.right, 2)
    M, rhs = cfv.boundaryCondition(bc)
    M = M - cfv.diffusionTerm(cfv.createFaceVariable(mesh, 0.5))
    rhs = rhs + cfv.constantSourceTerm(mesh, 1.0)
    return cfv.solvePDE(mesh, M, rhs, cfv.SolverOptions(**options)), M, rhs


class TestPython(unittest.TestCase):
    def test_every_geometry(self):
        for name, mesh in MESHES.items():
            with self.subTest(name):
                phi, M, rhs = poisson(mesh)
                shape = tuple(n + 2 for n in mesh.dims)
                self.assertEqual(phi.value.shape, shape)
                self.assertEqual(phi.interior.shape, mesh.dims)
                np.testing.assert_array_equal(phi.interior, phi.value[(slice(1, -1),) * len(shape)])
                # The matrix numbers the cells with the first index fastest.
                np.testing.assert_allclose(M @ phi.value.ravel("F"), rhs, atol=1e-10)
                np.testing.assert_allclose(sp.linalg.spsolve(M.tocsc(), rhs), phi.value.ravel("F"), rtol=1e-9)

    def test_axes_are_not_swapped(self):
        mesh = MESHES["3D"]
        x, y, z = np.meshgrid(mesh.cellcenters.x, mesh.cellcenters.y, mesh.cellcenters.z, indexing="ij")
        phi = cfv.createCellVariable(mesh, 2 * x + 3 * y + 5 * z)
        g = cfv.gradientTerm(phi)
        self.assertEqual([g.xvalue.shape, g.yvalue.shape, g.zvalue.shape], [(4, 4, 5), (3, 5, 5), (3, 4, 6)])
        np.testing.assert_allclose(g.xvalue[1:-1], 2)
        np.testing.assert_allclose(g.yvalue[:, 1:-1], 3)
        np.testing.assert_allclose(g.zvalue[:, :, 1:-1], 5)
        np.testing.assert_allclose(cfv.gradientCellTerm(phi).zvalue[:, :, 1:-1], 5)

    def test_volume(self):
        self.assertAlmostEqual(cfv.domainInt(cfv.createCellVariable(cfv.createMeshSpherical1D(6, 1.0), 1)), 4 / 3 * math.pi)
        self.assertAlmostEqual(cfv.domainInt(cfv.createCellVariable(MESHES["3D"], 2.0)), 12.0)
        self.assertEqual(cfv.cellVolume(MESHES["3D"]).interior.shape, (3, 4, 5))

    def test_arithmetic(self):
        mesh = MESHES["2D"]
        a = cfv.createCellVariable(mesh, np.arange(1.0, 21).reshape(4, 5))
        b = 3 - a / 2
        v, w = a.value, b.value
        for field, array in [
            (a + b, v + w), (a * b - 1, v * w - 1), (a**2, v**2), (2.0**a, 2.0**v), (np.float64(2) * a, 2 * v),
            (-a, -v), (abs(b), abs(w)), (a > b, v > w), (1 < a, 1 < v), (a == b, v == w),
            ((a > 3) & (b > 0), (v > 3) & (w > 0)), (~(a > 3), ~(v > 3)), (1 / (a + 1), 1 / (v + 1)),
            (cfv.celleval(np.exp, b), np.exp(w)), (cfv.celleval(np.maximum, a, b), np.maximum(v, w)),
            (cfv.celleval(lambda x, n: x * n, a, 3), 3 * v),
        ]:
            np.testing.assert_allclose(field.value, array, rtol=1e-15)
        u = cfv.funceval(np.sqrt, cfv.linearMean(a)) * 2
        np.testing.assert_allclose(u.yvalue, 2 * np.sqrt(cfv.linearMean(a).yvalue))
        with self.assertRaises(TypeError):
            a + u
        with self.assertRaises(TypeError):
            a * v
        with self.assertRaises(ValueError):
            a + cfv.createCellVariable(cfv.createMesh2D(3, 3, 1, 1), 1)

    def test_arrays_share_memory_with_the_field(self):
        phi = cfv.createCellVariable(MESHES["2D"], 1.0)
        phi.value[2, 3] = 7
        self.assertEqual(phi.interior[1, 2], 7)
        phi.value = 5
        self.assertEqual(phi.interior.min(), 5)
        other = phi.copy()
        other.value[:] = 0
        self.assertEqual(phi.value[1, 1], 5)
        interior = phi.interior
        values = phi.value
        side = cfv.createBC(MESHES["2D"]).left
        del phi
        gc.collect()
        np.zeros(10**6)
        self.assertEqual((values[1, 1], interior[1, 1], side.a.sum()), (5, 5, 5))

    def test_memory_layout_of_the_input(self):
        mesh = MESHES["2D"]
        values = np.arange(20.0).reshape(4, 5)
        for array in (values, np.asfortranarray(values), np.repeat(values, 2, axis=0)[::2], values.astype(int)):
            np.testing.assert_array_equal(cfv.createCellVariable(mesh, array).interior, values)
        padded = np.arange(42.0).reshape(6, 7)
        np.testing.assert_array_equal(cfv.createCellVariable(mesh, padded).value, padded)

    def test_transient_and_convection(self):
        mesh = cfv.createMesh1D(50, 1.0)
        bc = cfv.createBC(mesh)
        fixed(bc.left, 1)
        M_bc, rhs_bc = cfv.boundaryCondition(bc)
        u = cfv.createFaceVariable(mesh, 1.0)
        phi = cfv.createCellVariable(mesh, 0.0, bc)
        for _ in range(20):
            M_t, rhs_t = cfv.transientTerm(phi, 0.01, 1.0)
            M_c, rhs_c = cfv.convectionTvdTerm(u, phi, "MinMod")
            phi = cfv.solvePDE(mesh, M_t + M_c + M_bc, rhs_t + rhs_c + rhs_bc)
        self.assertAlmostEqual(cfv.domainInt(phi), 0.2, delta=0.01)  # inflow during t = 0.2
        porosity = cfv.createCellVariable(mesh, 0.3)
        self.assertAlmostEqual(cfv.transientTerm(phi, 0.5, porosity)[0][5, 5], 0.6)

    def test_solver_options(self):
        mesh = cfv.createMesh2D(40, 30, 1.0, 1.0)
        reference = poisson(mesh)[0].value
        libraries = [cfv.SolverLibrary.Eigen] + [cfv.SolverLibrary.MKL] * cfv.hasMKL()
        for threads in (1, 2):
            cfv.setSolverThreads(threads)
            for library in libraries:
                for solver in (cfv.LinearSolver.Direct, cfv.LinearSolver.Iterative):
                    with self.subTest(library=library, solver=solver, threads=threads):
                        phi, _, _ = poisson(mesh, library=library, solver=solver, tolerance=1e-12)
                        np.testing.assert_allclose(phi.value, reference, atol=1e-8)
        cfv.setMKLFolder("a folder that does not exist")  # other places are searched too
        if not cfv.hasMKL():
            with self.assertRaises(ValueError):
                poisson(mesh, library=cfv.SolverLibrary.MKL)

    def test_kept_solver(self):
        mesh = cfv.createMesh2D(40, 30, 1.0, 1.0)
        phi, M, rhs = poisson(mesh)
        solver = cfv.PDESolver()
        for reaction in (2.0, 5.0, 0.0):
            changed = M + cfv.linearSourceTerm(mesh, reaction)
            np.testing.assert_allclose(solver.solvePDE(mesh, changed, rhs).value, cfv.solvePDE(mesh, changed, rhs).value, atol=1e-9)
        self.assertEqual(solver.analysisCount, 1 if cfv.hasMKL() else 0)
        self.assertEqual(solver.factorizationCount, 3)
        np.testing.assert_allclose(solver.solvePDE(mesh, changed, 2.0 * rhs).value, 2.0 * phi.value, atol=1e-9)
        self.assertEqual(solver.factorizationCount, 3)
        np.testing.assert_allclose(solver.solveLinearSystem(M, rhs), phi.value.ravel(order="F"), atol=1e-9)
        iterative = cfv.PDESolver(cfv.SolverOptions(solver=cfv.LinearSolver.Iterative))
        np.testing.assert_allclose(iterative.solvePDE(mesh, M, rhs).value, phi.value, atol=1e-7)
        self.assertEqual(iterative.analysisCount, 0)

    def test_coupled_equations(self):
        mesh = MESHES["2D"]
        phi, M, rhs = poisson(mesh)
        identity = cfv.linearSourceTerm(mesh, 1.0)
        M_bc, _ = cfv.boundaryCondition(cfv.createBC(mesh))
        block = cfv.blockMatrix([[M, None], [-identity, identity + M_bc]])
        p, s = cfv.solveBlockPDE(mesh, block, cfv.blockVector([rhs, np.zeros_like(rhs)]))
        np.testing.assert_allclose(p.interior, phi.interior)
        np.testing.assert_allclose(s.interior, phi.interior)

    def test_errors(self):
        mesh = MESHES["2D"]
        for call in (
            lambda: cfv.createMesh1D(0, 1.0),
            lambda: cfv.createMesh1D(2.5, 1.0),
            lambda: cfv.createMesh2D(3, 3, 1.0, -1.0),
            lambda: cfv.createMesh1D(np.array([0.0, 2.0, 1.0])),
            lambda: cfv.createCellVariable(mesh, np.ones((5, 4))),
            lambda: setattr(cfv.createBC(mesh).left, "a", np.ones(4)),
            lambda: cfv.tvdMean(cfv.createCellVariable(mesh, 1), cfv.createFaceVariable(mesh, 1), "unknown"),
            lambda: cfv.setSolverThreads(0),
        ):
            self.assertRaises(ValueError, call)
        nan = sp.csc_matrix(np.full((2, 2), np.nan))
        self.assertRaises(RuntimeError, cfv.solveLinearSystem, nan, np.ones(2))

    def test_physics_and_output(self):
        sw = np.linspace(0, 1, 5)
        krw = cfv.krw(sw, 0.3, 0.1, 0.2, 2.0)
        self.assertEqual(krw.shape, sw.shape)
        self.assertEqual(krw[-1], 1)
        self.assertEqual(cfv.field2d(6, 4, 1e-12, 0.5, 0.2, 0.2).shape, (6, 4))
        if hasattr(cfv, "IF97"):
            self.assertAlmostEqual(cfv.IF97.psat_T(300.0), 0.353658941e-2, places=10)
        phi = poisson(MESHES["radial 2D"])[0]
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "ø.vtu")
            cfv.exportVtu(phi.domain, phi, path, cfv.VtuFormat.Binary)
            with open(path) as file:
                self.assertIn("UnstructuredGrid", file.read())
            missing = os.path.join(folder, "ø", "phi.vtu")
            with self.assertRaisesRegex(RuntimeError, "ø\" does not exist"):
                cfv.exportVtu(phi.domain, phi, missing)
            self.assertRaises(RuntimeError, cfv.VtuWriter, missing)


if __name__ == "__main__":
    unittest.main()
