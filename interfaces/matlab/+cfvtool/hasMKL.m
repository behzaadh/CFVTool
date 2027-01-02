function yes = hasMKL()
%HASMKL True if the interface is built with Intel oneMKL.

yes = cfvtool_mex('hasMKL');
end
