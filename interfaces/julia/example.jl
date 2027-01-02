# Steady convection and diffusion in 1D, compared with the exact solution:
#   d(u phi)/dx - D d2(phi)/dx2 = 0,   phi(0) = 1,   phi(L) = 0
using CFVTool

L, D, u = 1.0, 0.1, 1.0
mesh = createMesh1D(200, L)

BC = createBC(mesh)
BC.left.a = 0;  BC.left.b = 1;  BC.left.c = 1 # a*dphi/dx + b*phi = c
BC.right.a = 0; BC.right.b = 1; BC.right.c = 0

Mbc, RHS = boundaryCondition(BC)
M = convectionTerm(createFaceVariable(mesh, u)) - diffusionTerm(createFaceVariable(mesh, D)) + Mbc
phi = solvePDE(mesh, M, RHS)

x = mesh.cellcenters.x
exact = @. (exp(u * L / D) - exp(u * x / D)) / (exp(u * L / D) - 1)
largest = maximum(abs.(interiorValues(phi) - exact))
println("largest error: ", largest)
@assert largest < 1e-3

# using Plots
# scatter(x, interiorValues(phi)); plot!(x, exact)
