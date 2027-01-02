function g = gradientCellTerm(phi)
%GRADIENTCELLTERM Gradient of a cell field in the cells.

g = cfvtool_mex('gradientCellTerm', phi);
end
