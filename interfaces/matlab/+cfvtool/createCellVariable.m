function phi = createCellVariable(varargin)
%CREATECELLVARIABLE Field with one value per cell.
%   phi = createCellVariable(mesh, value) takes a number or an array without ghost cells.
%   phi = createCellVariable(mesh, value, BC) fills the ghost cells from BC (default: zero gradient).

phi = cfvtool_mex('createCellVariable', varargin{:});
end
