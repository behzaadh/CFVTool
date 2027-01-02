function V = cellVolume(mesh)
%CELLVOLUME Volume of every cell.

V = cfvtool_mex('cellVolume', mesh);
end
