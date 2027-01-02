function r = funceval(f, varargin)
%FUNCEVAL Apply a function to face fields.
%   r = funceval(f, a, b, ...) calls f with the arrays of the fields a, b, ...
%   Numbers are passed on unchanged.
%
%   Example: funceval(@(x) x.^2, u)

r = cfvtool.Field.apply(f, varargin{:});
end
