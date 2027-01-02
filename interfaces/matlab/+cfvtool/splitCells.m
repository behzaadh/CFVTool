function varargout = splitCells(mesh, x)
%SPLITCELLS Split the solution of coupled equations into cell fields.
%   [p, s] = splitCells(mesh, x), with x from [M11 M12; M21 M22] \ [b1; b2].

[varargout{1:max(nargout, 1)}] = cfvtool_mex('splitCells', mesh, x);
end
