function run_profiling(cfvtoolFolder, fvtoolFolder, maxSteps, resultsFile)
%RUN_PROFILING Measure the acidizing simulation with the original toolbox and with the C++ backend.
%   run_profiling(cfvtoolFolder, fvtoolFolder) runs every case until breakthrough, one after another, and
%   writes results.csv in this folder. This takes about 75 minutes: close other programs first.
%   run_profiling(cfvtoolFolder, fvtoolFolder, 30, 'quick.csv') runs 30 time steps only.
%
%   cfvtoolFolder  <build folder>/matlab, with the package +cfvtool
%   fvtoolFolder   original toolbox, https://github.com/FiniteVolumeTransportPhenomena/FVTool
%
%   Each case first runs for two time steps without measuring, because MATLAB compiles a function when it
%   is first called.

arguments
    cfvtoolFolder {mustBeFolder}
    fvtoolFolder {mustBeFolder}
    maxSteps (1, 1) double = 20000
    resultsFile {mustBeTextScalar} = fullfile(fileparts(mfilename('fullpath')), 'results.csv')
end

addpath(cfvtoolFolder)
folder = pwd;
restore = onCleanup(@() cd(folder));
run(fullfile(fvtoolFolder, 'FVToolStartUp.m')) % changes the folder
cd(folder)

cases = {'cfvtool', 'pardiso', 8; 'cfvtool', 'pardiso', 1; 'fvtool', 'backslash', 8; 'fvtool', 'backslash', 1; ...
    'cfvtool', 'backslash', 8; 'cfvtool', 'backslash', 1; 'cfvtool', 'bicgstab', 1; 'cfvtool', 'sparselu', 1};
if ~cfvtool.hasMKL
    disp('cfvtool is built without MKL: no runs with PARDISO')
    cases = cases(~strcmp(cases(:, 2), 'pardiso'), :);
end

results = table;
for i = 1:size(cases, 1)
    acidizing_core_flood(cases{i, :}, 2);
    result = acidizing_core_flood(cases{i, :}, maxSteps);
    fprintf('%s, %s, %d thread(s): %.1f s, %.1f s of it in the linear solver, %d steps, mean porosity %.10f\n', ...
        result.toolbox, result.solver, result.threads, result.total_s, result.linear_solver_s, result.steps, result.mean_porosity)
    results = [results; struct2table(result, 'AsArray', true)]; %#ok<AGROW>
    writetable(results, resultsFile)
end
end
