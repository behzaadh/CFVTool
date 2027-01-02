function mesh = createMeshSpherical3D(varargin)
%CREATEMESHSPHERICAL3D Mesh in r, theta and phi of a sphere.
%   mesh = createMeshSpherical3D(Nr, Ntheta, Nphi, Lr, Ltheta, Lphi) has equal cells.
%   mesh = createMeshSpherical3D(rfaces, thetafaces, phifaces) uses the given face positions.

mesh = cfvtool_mex('createMeshSpherical3D', varargin{:});
end
