function mesh = createMesh2D(varargin)
%CREATEMESH2D Cartesian mesh in x and y.
%   mesh = createMesh2D(Nx, Ny, Lx, Ly) has equal cells.
%   mesh = createMesh2D(xfaces, yfaces) uses the given face positions.

mesh = cfvtool_mex('createMesh2D', varargin{:});
end
