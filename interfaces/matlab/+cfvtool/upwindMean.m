function f = upwindMean(phi, u)
%UPWINDMEAN Value of the upstream cell on the faces.

f = cfvtool_mex('upwindMean', phi, u);
end
