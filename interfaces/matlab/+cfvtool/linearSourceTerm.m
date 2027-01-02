function M = linearSourceTerm(varargin)
%LINEARSOURCETERM Matrix of k*phi.
%   M = linearSourceTerm(k) for a cell field k.
%   M = linearSourceTerm(mesh, k) for a number k.

M = cfvtool_mex('linearSourceTerm', varargin{:});
end
