function mesh = createMeshSpherical1D(varargin)
%CREATEMESHSPHERICAL1D Mesh in the radius r of a sphere.
%   mesh = createMeshSpherical1D(Nr, Lr) has equal cells.
%   mesh = createMeshSpherical1D(rfaces) uses the given face positions.

mesh = cfvtool_mex('createMeshSpherical1D', varargin{:});
end
