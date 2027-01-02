function RHS = convectionTvdRHS(varargin)
%CONVECTIONTVDRHS Right-hand side of convectionTvdTerm.
%   RHS = convectionTvdRHS(u, phi, limiter)

RHS = cfvtool_mex('convectionTvdRHS', varargin{:});
end
