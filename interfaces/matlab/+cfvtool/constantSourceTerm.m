function RHS = constantSourceTerm(varargin)
%CONSTANTSOURCETERM Right-hand side of a source s.
%   RHS = constantSourceTerm(s) for a cell field s.
%   RHS = constantSourceTerm(mesh, s) for a number s.

RHS = cfvtool_mex('constantSourceTerm', varargin{:});
end
