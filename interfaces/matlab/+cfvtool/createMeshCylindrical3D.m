function mesh = createMeshCylindrical3D(varargin)
%CREATEMESHCYLINDRICAL3D Mesh in r, theta and z of a cylinder.
%   mesh = createMeshCylindrical3D(Nr, Ntheta, Nz, Lr, Ltheta, Lz) has equal cells.
%   mesh = createMeshCylindrical3D(rfaces, thetafaces, zfaces) uses the given face positions.

mesh = cfvtool_mex('createMeshCylindrical3D', varargin{:});
end
