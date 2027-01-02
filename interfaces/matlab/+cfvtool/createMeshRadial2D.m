function mesh = createMeshRadial2D(varargin)
%CREATEMESHRADIAL2D Mesh in r and theta of a disc.
%   mesh = createMeshRadial2D(Nr, Ntheta, Lr, Ltheta) has equal cells.
%   mesh = createMeshRadial2D(rfaces, thetafaces) uses the given face positions.

mesh = cfvtool_mex('createMeshRadial2D', varargin{:});
end
