function f = geometricMean(phi)
%GEOMETRICMEAN Geometric average on the faces.

f = cfvtool_mex('geometricMean', phi);
end
