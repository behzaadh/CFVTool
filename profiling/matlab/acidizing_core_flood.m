function result = acidizing_core_flood(toolbox, solver, threads, maxSteps)
%ACIDIZING_CORE_FLOOD The simulation of ../acidizing_core_flood.hpp in MATLAB, to compare two toolboxes.
%   result = acidizing_core_flood(toolbox, solver, threads, maxSteps)
%
%   toolbox   'fvtool'   original toolbox, written in MATLAB
%             'cfvtool'  MATLAB interface of CFVTool, calculated in C++
%   solver    'backslash'  solver of MATLAB: the only one of fvtool, and the default of cfvtool without MKL
%             'pardiso'    direct solver of Intel oneMKL, the default of cfvtool with MKL
%             'bicgstab'   iterative solver of Eigen
%             'sparselu'   direct solver of Eigen
%   threads   number of threads
%   maxSteps  stop early, for a quick look (default: until breakthrough)
%
%   Both toolboxes run exactly the code below. The folders must be on the path; see run_profiling.m.

arguments
    toolbox {mustBeMember(toolbox, {'fvtool', 'cfvtool'})}
    solver {mustBeMember(solver, {'backslash', 'pardiso', 'bicgstab', 'sparselu'})}
    threads (1, 1) double
    maxSteps (1, 1) double = 20000
end

fv = functionsOf(toolbox);
maxNumCompThreads(threads);
if strcmp(toolbox, 'cfvtool')
    cfvtool.setSolverThreads(threads);
    switch solver
        case 'pardiso'
            options = {'library', 'MKL'};
        case 'bicgstab' % the settings of ../eigen_iterative_ilut.cpp
            options = {'library', 'Eigen', 'solver', 'iterative', 'dropTolerance', 1e-4, 'fillFactor', 10};
        case 'sparselu'
            options = {'library', 'Eigen'};
        case 'backslash'
            options = {'library', 'MATLAB'};
    end
    pressureSolver = cfvtool.PDESolver(options{:});
    acidSolver = cfvtool.PDESolver(options{:});
    solvePressure = @(mesh, M, RHS) pressureSolver.solvePDE(mesh, M, RHS);
    solveAcid = @(mesh, M, RHS) acidSolver.solvePDE(mesh, M, RHS);
else
    assert(strcmp(solver, 'backslash'), 'fvtool solves with the backslash operator')
    solvePressure = fv.solvePDE;
    solveAcid = fv.solvePDE;
end

start = tic;
solverSeconds = 0;

% Units: cm, s, g, darcy, cp and atm. The model is explained in ../acidizing_core_flood.hpp.
L = 15.24; H = 3.81; nx = 500; ny = 125;
r0 = 0.001; a0 = 50; K0 = 0.1; ks = 0.2; Dm = 3.6e-5; nu = 0.01; mu = 1; pExit = 68;
ShInf = 3.66; eps0 = 0.2; dEps = 0.15; beta = 2; gama = 1; alphaOs = 0.5; lambdaX = 0.5; lambdaT = 0.1;
u0 = 0.01; alpha = 1.37; rhoSolid = 2.71; cInlet = 0.05;
dt = 0.003*L/u0;

permeabilityOf = @(Eps) K0*(Eps/eps0).^gama.*(Eps*(1 - eps0)./(eps0*(1 - Eps))).^(2*beta);
radiusOf = @(Eps, K) r0*(K*eps0./(K0*Eps)).^0.5;
areaOf = @(Eps, radius) a0*Eps*r0./(eps0*radius);
massTransfer = @(radius, speed) (ShInf + 0.7*(2*radius.*speed/nu).^0.5*(nu/Dm)^(1/3))*Dm/2./radius;
pressureDrop = @(p) mean(p.value(1, 2:ny+1) + p.value(2, 2:ny+1) - p.value(nx+1, 2:ny+1) - p.value(nx+2, 2:ny+1))/2;

mesh = fv.createMesh2D(nx, ny, L, H);
rng('default') % the random numbers of a new session, which the C++ program uses too
Eps = fv.createCellVariable(mesh, eps0 + dEps - 2*dEps*rand(nx, ny));
K = permeabilityOf(Eps);
radius = radiusOf(Eps, K);
area = areaOf(Eps, radius);
kc = massTransfer(radius, u0);
c = fv.createCellVariable(mesh, 0);

BCp = fv.createBC(mesh); % pressure: injection rate on the left, fixed value on the right
BCp.left.c(:) = u0;
BCp.right.a(:) = 0;
BCp.right.b(:) = 1;
BCp.right.c(:) = pExit;
BCc = fv.createBC(mesh); % acid: total flux on the left, zero gradient on the right
BCc.left.b(:) = u0;
BCc.left.c(:) = u0*cInlet;

time = 0;
for step = 1:maxSteps
    % Pressure
    rate = kc*ks./(ks + kc).*area;
    permeability = fv.harmonicMean(K/mu);
    BCp.left.a(:) = -permeability.xvalue(1, :);
    [Mbc, RHSbc] = fv.boundaryCondition(BCp);
    M = Mbc - fv.diffusionTerm(permeability);
    RHS = RHSbc - fv.constantSourceTerm(c.*rate*alpha/rhoSolid);
    clock = tic;
    p = solvePressure(mesh, M, RHS);
    solverSeconds = solverSeconds + toc(clock);
    if step == 1
        initialDrop = pressureDrop(p);
    end
    u = -permeability.*fv.gradientTerm(p);
    speed = fv.createCellVariable(mesh, sqrt(((u.xvalue(1:nx, :) + u.xvalue(2:nx+1, :))/2).^2 + ...
        ((u.yvalue(:, 1:ny) + u.yvalue(:, 2:ny+1))/2).^2));

    % Acid concentration
    molecular = alphaOs*Dm*Eps;
    dispersion = fv.harmonicMean(molecular + 2*lambdaX*speed.*radius);
    transverse = fv.harmonicMean(molecular + 2*lambdaT*speed.*radius);
    dispersion.yvalue = transverse.yvalue;
    BCc.left.a(:) = -dispersion.xvalue(1, :);
    [Mbc, RHSbc] = fv.boundaryCondition(BCc);
    [Mt, RHSt] = fv.transientTerm(c, dt, Eps);
    M = Mt + Mbc + fv.convectionUpwindTerm(u) - fv.diffusionTerm(dispersion) + fv.linearSourceTerm(rate);
    clock = tic;
    c = solveAcid(mesh, M, RHSt + RHSbc);
    solverSeconds = solverSeconds + toc(clock);
    c.value(c.value > 1) = cInlet;

    % Dissolution, with the mass transfer of the new velocity
    kc = massTransfer(radius, speed);
    Eps = Eps + dt*alpha/rhoSolid*c.*area.*kc*ks./(ks + kc);
    Eps.value(1, :) = 0.99; % open space in front of the core
    K = permeabilityOf(Eps);
    radius = radiusOf(Eps, K);
    area = areaOf(Eps, radius);
    kc = massTransfer(radius, speed);

    if pressureDrop(p) < initialDrop/100
        break % breakthrough
    end
    time = time + dt;
end

result = struct('toolbox', toolbox, 'solver', solver, 'threads', threads, 'steps', step, 'total_s', toc(start), ...
    'linear_solver_s', solverSeconds, 'pore_volumes', u0*time/eps0/L, ...
    'mean_porosity', mean(Eps.value(2:end-1, 2:end-1), 'all'));
end

function fv = functionsOf(toolbox)
% The functions have the same names in both toolboxes; those of cfvtool are in a package.
prefix = '';
if strcmp(toolbox, 'cfvtool')
    prefix = 'cfvtool.';
end
for name = {'createMesh2D', 'createCellVariable', 'createBC', 'harmonicMean', 'gradientTerm', 'boundaryCondition', ...
        'diffusionTerm', 'convectionUpwindTerm', 'transientTerm', 'linearSourceTerm', 'constantSourceTerm', 'solvePDE'}
    fv.(name{1}) = str2func([prefix name{1}]);
end
end
