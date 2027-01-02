function f = harmonicMean(phi)
%HARMONICMEAN Harmonic average on the faces, for diffusion coefficients.

f = cfvtool_mex('harmonicMean', phi);
end
