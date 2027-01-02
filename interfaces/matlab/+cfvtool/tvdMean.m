function f = tvdMean(varargin)
%TVDMEAN Face values with a flux limiter.
%   f = tvdMean(phi, u, limiter); the default limiter is 'SUPERBEE'.

f = cfvtool_mex('tvdMean', varargin{:});
end
