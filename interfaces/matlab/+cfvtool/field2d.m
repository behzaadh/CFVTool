function k = field2d(varargin)
%FIELD2D Random permeability field.
%   k = field2d(Nx, Ny, k_avg, V_dp, clx, cly, seed), with the Dykstra-Parsons
%   coefficient V_dp and the correlation lengths clx and cly relative to the domain.

k = cfvtool_mex('field2d', varargin{:});
end
