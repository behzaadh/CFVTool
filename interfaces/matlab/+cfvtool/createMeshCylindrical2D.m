function mesh = createMeshCylindrical2D(varargin)
%CREATEMESHCYLINDRICAL2D Mesh in r and z of a cylinder.
%   mesh = createMeshCylindrical2D(Nr, Nz, Lr, Lz) has equal cells.
%   mesh = createMeshCylindrical2D(rfaces, zfaces) uses the given face positions.

mesh = cfvtool_mex('createMeshCylindrical2D', varargin{:});
end
