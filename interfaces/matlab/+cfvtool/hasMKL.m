function yes = hasMKL()
%HASMKL True if Intel oneMKL was found on this computer.
%   Without it, solvePDE uses the solver of MATLAB. See also setMKLFolder.

yes = cfvtool_mex('hasMKL');
end
