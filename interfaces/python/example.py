# Steady convection and diffusion in 1D, compared with the exact solution:
#   d(u phi)/dx - D d2(phi)/dx2 = 0,   phi(0) = 1,   phi(L) = 0
import numpy as np

import cfvtool4py as cfv

L, D, u = 1.0, 0.1, 1.0
mesh = cfv.createMesh1D(200, L)

bc = cfv.createBC(mesh)
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1  # a dphi/dx + b phi = c
bc.right.a, bc.right.b, bc.right.c = 0, 1, 0

M_bc, rhs = cfv.boundaryCondition(bc)
M = cfv.convectionTerm(cfv.createFaceVariable(mesh, u)) - cfv.diffusionTerm(cfv.createFaceVariable(mesh, D)) + M_bc
phi = cfv.solvePDE(mesh, M, rhs)

x = mesh.cellcenters.x
exact = (np.exp(u * L / D) - np.exp(u * x / D)) / (np.exp(u * L / D) - 1)
print(f"largest error: {abs(phi.interior - exact).max():.1e}")
assert abs(phi.interior - exact).max() < 1e-3

# import matplotlib.pyplot as plt
# plt.plot(x, phi.interior, "o", x, exact, "-"); plt.show()
