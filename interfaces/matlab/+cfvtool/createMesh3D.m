function mesh = createMesh3D(varargin)
%CREATEMESH3D Cartesian mesh in x, y and z.
%   mesh = createMesh3D(Nx, Ny, Nz, Lx, Ly, Lz) has equal cells.
%   mesh = createMesh3D(xfaces, yfaces, zfaces) uses the given face positions.

mesh = cfvtool_mex('createMesh3D', varargin{:});
end
