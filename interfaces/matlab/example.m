% Steady convection and diffusion in 1D, compared with the exact solution:
%   d(u phi)/dx - D d2(phi)/dx2 = 0,   phi(0) = 1,   phi(L) = 0
import cfvtool.*

L = 1; D = 0.1; u = 1;
mesh = createMesh1D(200, L);

BC = createBC(mesh);
BC.left.a = 0;  BC.left.b = 1;  BC.left.c = 1; % a*dphi/dx + b*phi = c
BC.right.a = 0; BC.right.b = 1; BC.right.c = 0;

[Mbc, RHS] = boundaryCondition(BC);
M = convectionTerm(createFaceVariable(mesh, u)) - diffusionTerm(createFaceVariable(mesh, D)) + Mbc;
phi = solvePDE(mesh, M, RHS);

x = mesh.cellcenters.x;
exact = (exp(u*L/D) - exp(u*x/D))/(exp(u*L/D) - 1);
err = max(abs(interiorValues(phi) - exact));
fprintf('largest error: %.1e\n', err);
assert(err < 1e-3)

% plot(x, interiorValues(phi), 'o', x, exact, '-')
