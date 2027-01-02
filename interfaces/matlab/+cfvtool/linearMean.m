function f = linearMean(phi)
%LINEARMEAN Linear interpolation to the faces.

f = cfvtool_mex('linearMean', phi);
end
