function BC = createBC(mesh)
%CREATEBC Boundary conditions with zero gradient on every side.
%   Each side has the equation a*dphi/dx + b*phi = c, with one value per face.
%   The derivative follows the axis of the side (x, y or z), not the outward normal.
%   Fixed value 5 on the left: BC.left.a(:) = 0; BC.left.b(:) = 1; BC.left.c(:) = 5;
%   Periodic in x: BC.left.periodic = 1; BC.right.periodic = 1;

BC = cfvtool_mex('createBC', mesh);
end
