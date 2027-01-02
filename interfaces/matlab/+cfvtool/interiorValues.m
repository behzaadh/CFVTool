function values = interiorValues(phi)
%INTERIORVALUES Values of a cell field without the ghost cells.

values = cfvtool_mex('interiorValues', phi);
end
