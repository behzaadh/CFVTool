function [M, RHS] = transientTerm(varargin)
%TRANSIENTTERM Matrix and right-hand side of alfa*dphi/dt.
%   [M, RHS] = transientTerm(phi_old, dt, alfa); alfa is a number (default 1) or a cell field.

[M, RHS] = cfvtool_mex('transientTerm', varargin{:});
end
