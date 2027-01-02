function setSolverThreads(threads)
%SETSOLVERTHREADS Number of threads of the linear solvers.
%   Use at most the number of physical cores.

cfvtool_mex('setSolverThreads', threads);
end
