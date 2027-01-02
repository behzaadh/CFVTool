function mesh = createMesh1D(varargin)
%CREATEMESH1D Cartesian mesh in x.
%   mesh = createMesh1D(Nx, Lx) has equal cells.
%   mesh = createMesh1D(xfaces) uses the given face positions.

mesh = cfvtool_mex('createMesh1D', varargin{:});
end
