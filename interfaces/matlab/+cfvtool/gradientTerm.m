function f = gradientTerm(phi)
%GRADIENTTERM Gradient of a cell field on the faces.

f = cfvtool_mex('gradientTerm', phi);
end
