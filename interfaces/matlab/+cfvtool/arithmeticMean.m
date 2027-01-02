function f = arithmeticMean(phi)
%ARITHMETICMEAN Average on the faces, weighted with the cell size.

f = cfvtool_mex('arithmeticMean', phi);
end
