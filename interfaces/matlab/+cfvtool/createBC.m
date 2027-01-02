function BC = createBC(mesh)
%CREATEBC Boundary conditions with zero gradient on every side.
%   Each side has the equation a*dphi/dn + b*phi = c, with one value per face.
%   Fixed value 5 on the left: BC.left.a(:) = 0; BC.left.b(:) = 1; BC.left.c(:) = 5;
%   Periodic in x: BC.left.periodic = 1; BC.right.periodic = 1;

BC = cfvtool_mex('createBC', mesh);
end
