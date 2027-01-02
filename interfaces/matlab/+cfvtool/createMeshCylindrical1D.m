function mesh = createMeshCylindrical1D(varargin)
%CREATEMESHCYLINDRICAL1D Mesh in the radius r of a cylinder.
%   mesh = createMeshCylindrical1D(Nr, Lr) has equal cells.
%   mesh = createMeshCylindrical1D(rfaces) uses the given face positions.

mesh = cfvtool_mex('createMeshCylindrical1D', varargin{:});
end
