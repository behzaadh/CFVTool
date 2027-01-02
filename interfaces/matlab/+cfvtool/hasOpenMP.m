function yes = hasOpenMP()
%HASOPENMP True if the interface is built with OpenMP.

yes = cfvtool_mex('hasOpenMP');
end
