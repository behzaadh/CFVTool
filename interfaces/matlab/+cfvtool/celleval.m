function r = celleval(f, varargin)
%CELLEVAL Apply a function to cell fields.
%   r = celleval(f, a, b, ...) calls f with the arrays of the fields a, b, ...
%   Numbers are passed on unchanged.
%
%   Example: celleval(@(x) x.^2, phi)

r = cfvtool.Field.apply(f, varargin{:});
end
