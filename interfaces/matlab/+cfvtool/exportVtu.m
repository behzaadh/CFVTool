function exportVtu(varargin)
%EXPORTVTU Write a cell field for ParaView.
%   exportVtu(mesh, phi, 'phi.vtu') writes text.
%   exportVtu(mesh, phi, 'phi.vtu', 'binary') writes a smaller file with full precision.

cfvtool_mex('exportVtu', varargin{:});
end
