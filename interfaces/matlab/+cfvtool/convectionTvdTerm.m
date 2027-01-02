function [M, RHS] = convectionTvdTerm(varargin)
%CONVECTIONTVDTERM Matrix and right-hand side of div(u phi) with a flux limiter.
%   [M, RHS] = convectionTvdTerm(u, phi, limiter); the default limiter is 'SUPERBEE'.

[M, RHS] = cfvtool_mex('convectionTvdTerm', varargin{:});
end
