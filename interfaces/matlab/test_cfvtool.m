function test_cfvtool
%TEST_CFVTOOL Tests the package cfvtool. The folder <build folder>/matlab must be on the path.
%   An error stops the test.

import cfvtool.*

meshes = {createMesh1D(7, 2), createMeshCylindrical1D([1 1.5 2.5 3]), createMeshSpherical1D(6, 1), ...
    createMesh2D(4, 5, 1, 2), createMeshCylindrical2D(4, 5, 1, 2), createMeshRadial2D(4, 5, 1, pi), ...
    createMesh3D(3, 4, 5, 1, 2, 3), createMeshCylindrical3D(3, 4, 5, 1, pi, 3), ...
    createMeshSpherical3D(linspace(1, 2, 4), linspace(0.5, 1.5, 5), linspace(0, 1, 6))};

% every geometry: size of the arrays, and the solution against the backslash operator
for i = 1:numel(meshes)
    mesh = meshes{i};
    [phi, M, RHS] = poisson(mesh);
    assert(isequal(size(interiorValues(phi)), size(zeros([mesh.dims, 1]))))
    assert(isequal(size(phi.value), size(zeros([mesh.dims + 2, 1]))))
    near(M\RHS, phi.value(:), 1e-9)
end

% axes are not swapped
mesh = meshes{7};
[x, y, z] = ndgrid(mesh.cellcenters.x, mesh.cellcenters.y, mesh.cellcenters.z);
g = gradientTerm(createCellVariable(mesh, 2*x + 3*y + 5*z));
assert(isequal(size(g.xvalue), [4 4 5]) && isequal(size(g.yvalue), [3 5 5]) && isequal(size(g.zvalue), [3 4 6]))
near(g.xvalue(2:end-1,:,:), 2, 1e-12)
near(g.yvalue(:,2:end-1,:), 3, 1e-12)
near(g.zvalue(:,:,2:end-1), 5, 1e-12)
near(domainInt(createCellVariable(mesh, 2)), 12, 1e-12)
near(domainInt(cellVolume(meshes{1})), 2*2/7, 1e-12)

% arithmetic of fields
mesh = meshes{4};
a = createCellVariable(mesh, reshape(1:20, 4, 5));
b = 3 - a/2;
v = a.value; w = b.value;
near(getfield(a.*b - 1, 'value'), v.*w - 1, 0)
near(getfield(2.^a + a.^2, 'value'), 2.^v + v.^2, 0)
near(getfield((a > 3) & ~(b > 0), 'value'), (v > 3) & ~(w > 0), 0)
near(getfield(celleval(@max, a, b), 'value'), max(v, w), 0)
near(getfield(sqrt(abs(b)), 'value'), sqrt(abs(w)), 0)
u = 2*linearMean(a);
near(getfield(funceval(@(x) x.^2, u), 'yvalue'), u.yvalue.^2, 0)
fails(@() a + u)
fails(@() a + createCellVariable(createMesh2D(3, 3, 1, 1), 1))

% a front that moves with the velocity 1 during 0.2
mesh = createMesh1D(50, 1);
BC = createBC(mesh);
BC.left.a(:) = 0; BC.left.b(:) = 1; BC.left.c(:) = 1;
[Mbc, RHSbc] = boundaryCondition(BC);
phi = createCellVariable(mesh, 0, BC);
u = createFaceVariable(mesh, 1);
for step = 1:20
    [Mt, RHSt] = transientTerm(phi, 0.01, 1);
    [Mc, RHSc] = convectionTvdTerm(u, phi, 'MinMod');
    phi = solvePDE(mesh, Mt + Mc + Mbc, RHSt + RHSc + RHSbc);
end
near(domainInt(phi), 0.2, 0.01)
Mt = transientTerm(phi, 0.5, createCellVariable(mesh, 0.3));
near(full(Mt(5, 5)), 0.6, 1e-12)

% solver options
mesh = createMesh2D(40, 30, 1, 1);
[phi, M, RHS] = poisson(mesh);
libraries = {'Eigen', 'MATLAB'};
if hasMKL
    libraries{end+1} = 'MKL';
else
    fails(@() solvePDE(mesh, M, RHS, 'library', 'MKL'))
end
for threads = 1:2
    setSolverThreads(threads)
    for library = libraries
        for solver = {'direct', 'iterative'}
            if strcmp(library{1}, 'MATLAB') && strcmp(solver{1}, 'iterative')
                fails(@() solvePDE(mesh, M, RHS, 'library', 'MATLAB', 'solver', 'iterative'))
                continue
            end
            p = solvePDE(mesh, M, RHS, 'library', library{1}, 'solver', solver{1}, 'tolerance', 1e-12);
            near(p.value, phi.value, 1e-8)
        end
    end
end
fails(@() solvePDE(mesh, M, RHS, 'solver', 'unknown'))
fails(@() solvePDE(mesh, M, RHS, 'solver'))

% every direct solver gives the same answer to difficult systems
closed = boundaryCondition(createBC(mesh)) - diffusionTerm(createFaceVariable(mesh, 1));
small = createMesh1D(20, 1);
smallClosed = boundaryCondition(createBC(small)) - diffusionTerm(createFaceVariable(small, 1));
tiny = 1e-15*M;
tiny(1:3, :) = M(1:3, :);
for library = [{'automatic'}, libraries]
    fails(@() solvePDE(mesh, closed, constantSourceTerm(mesh, 1), 'library', library{1}))
    fails(@() solvePDE(mesh, NaN*M, RHS, 'library', library{1}))
    fails(@() solvePDE(small, M, RHS, 'library', library{1}))
    fails(@() solvePDE(mesh, M, RHS(1:5), 'library', library{1}))
    fails(@() solvePDE(mesh, full(M), RHS, 'library', library{1}))
    b = smallClosed*(1:22)';
    near(smallClosed*solveLinearSystem(smallClosed, b, 'library', library{1}), b, 1e-9) % least squares
    near(solveLinearSystem(tiny, tiny*phi.value(:), 'library', library{1}), phi.value(:), 1e-8)
    near(solveLinearSystem(M, 0*RHS, 'library', library{1}), 0*RHS, 0)
end

% solver that is kept between time steps
for library = libraries
    solver = PDESolver('library', library{1});
    for factor = [1 2 0]
        near(getfield(solver.solvePDE(mesh, M, factor*RHS), 'value'), factor*phi.value, 1e-9)
    end
    assert(solver.factorizationCount == 1)
    fails(@() solver.solvePDE(mesh, closed, constantSourceTerm(mesh, 1)))
    near(solver.solveLinearSystem(M, RHS), phi.value(:), 1e-9)
end
solver = PDESolver;
for reaction = [2 5 0]
    changed = M + linearSourceTerm(mesh, reaction);
    near(getfield(solver.solvePDE(mesh, changed, RHS), 'value'), getfield(solvePDE(mesh, changed, RHS), 'value'), 1e-9)
end
assert(solver.factorizationCount == 3)
near(getfield(solver.solvePDE(mesh, changed, 2*RHS), 'value'), 2*phi.value, 1e-9)
assert(solver.factorizationCount == 3)
near(solver.solveLinearSystem(M, RHS), phi.value(:), 1e-9)
assert(solver.analysisCount == hasMKL)
iterative = PDESolver('solver', 'iterative');
near(getfield(iterative.solvePDE(mesh, M, RHS), 'value'), phi.value, 1e-7)
clear iterative
assert(solver.analysisCount == hasMKL)
delete(solver)
assert(~isvalid(solver))
fails(@() PDESolver('solver', 'unknown'))

% threads of a large system must not stop MATLAB when it unloads the package or exits
setSolverThreads(4)
large = createMesh2D(100, 100, 1, 1);
[phi, M, RHS] = poisson(large);
p = solvePDE(large, M, RHS, 'solver', 'iterative', 'tolerance', 1e-12);
near(p.value, phi.value, 1e-7)
clear mex %#ok<CLMEX>
pause(0.5)

% coupled equations
mesh = createMesh2D(40, 30, 1, 1);
[phi, M, RHS] = poisson(mesh);
[p, s] = splitCells(mesh, [M, 0*M; 0*M, M]\[RHS; 2*RHS]);
near(2*p.value, s.value, 1e-9)

% wrong input gives an error and does not stop MATLAB
fails(@() createMesh1D(0, 1))
fails(@() createMesh1D(2.5, 1))
fails(@() createMesh1D([0 2 1]))
fails(@() createMesh2D(3, 3, 1))
fails(@() createCellVariable(mesh, ones(3, 2)))
fails(@() createCellVariable(5, 1))
fails(@() diffusionTerm(phi))
fails(@() diffusionTerm('text'))
fails(@() tvdMean(phi, createFaceVariable(mesh, 1), 'unknown'))
fails(@() setSolverThreads(0))
fails(@() solveLinearSystem(sparse([NaN 1; 1 1]), [1; 1]))
fails(@() solveLinearSystem(ones(2), [1; 1]))

% physics and output
sw = linspace(0, 1, 5);
k = krw(sw, 0.3, 0.1, 0.2, 2);
assert(isequal(size(k), size(sw)) && k(end) == 1)
assert(isequal(pc_drain(sw, 1e5, 0.1, 2), pc_drain(sw, 1e5, 0.1, 2, 1e7)))
assert(isequal(size(field2d(6, 4, 1e-12, 0.5, 0.2, 0.2)), [6 4]))
file = [tempname char(248) '.vtu']; % with a letter that is not ASCII
exportVtu(mesh, phi, file, 'binary')
fails(@() exportVtu(mesh, phi, fullfile(tempname, 'phi.vtu'))) % no such folder
assert(contains(fileread(file), 'UnstructuredGrid'))
delete(file)

disp('all tests of the package cfvtool passed')
end

function [phi, M, RHS] = poisson(mesh)
BC = cfvtool.createBC(mesh);
BC.left.a(:) = 0;  BC.left.b(:) = 1;  BC.left.c(:) = 1;
BC.right.a(:) = 0; BC.right.b(:) = 1; BC.right.c(:) = 2;
[Mbc, RHSbc] = cfvtool.boundaryCondition(BC);
M = Mbc - cfvtool.diffusionTerm(cfvtool.createFaceVariable(mesh, 0.5));
RHS = RHSbc + cfvtool.constantSourceTerm(mesh, 1);
phi = cfvtool.solvePDE(mesh, M, RHS);
end

function near(actual, expected, tolerance)
assert(all(abs(actual - expected) <= tolerance*max(1, max(abs(expected(:)))), 'all'))
end

function fails(f)
try
    f();
catch e
    assert(startsWith(e.identifier, 'cfvtool:'), 'unexpected error: %s', e.message)
    return
end
error('no error from %s', func2str(f))
end
