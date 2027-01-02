# Tests the Julia package. The folder <build folder>/julia must be in LOAD_PATH.
using CFVTool, SparseArrays, Test
using CFVTool: IF97

const meshes = [
    createMesh1D(7, 2.0), createMeshCylindrical1D([1, 1.5, 2.5, 3]), createMeshSpherical1D(6, 1),
    createMesh2D(4, 5, 1, 2), createMeshCylindrical2D(4, 5, 1, 2), createMeshRadial2D(4, 5, 1, pi),
    createMesh3D(3, 4, 5, 1, 2, 3), createMeshCylindrical3D(3, 4, 5, 1, pi, 3),
    createMeshSpherical3D(range(1, 2, 4), range(0.5, 1.5, 5), range(0, 1, 6))]
const mesh2, mesh3 = meshes[4], meshes[7]
near(a, b, tolerance=1e-9) = size(a) == size(b) && all(abs.(a .- b) .<= tolerance)

function poisson(mesh; options...)
    BC = createBC(mesh)
    BC.left.a = 0; BC.left.b = 1; BC.left.c = 1
    BC.right.a .= 0; BC.right.b .= 1; BC.right.c .= 2
    M, RHS = boundaryCondition(BC)
    M -= diffusionTerm(createFaceVariable(mesh, 0.5))
    RHS += constantSourceTerm(mesh, 1)
    return solvePDE(mesh, M, RHS; options...), M, RHS
end

@testset "CFVTool" begin
    @testset "every geometry: $mesh, $(mesh.dimension)" for mesh in meshes
        phi, M, RHS = poisson(mesh)
        @test size(phi.value) == mesh.dims .+ 2
        @test interiorValues(phi) == phi.value[map(n -> 2:n+1, mesh.dims)...]
        @test near(M * vec(phi.value), RHS) # the first index changes fastest
        @test near(M \ RHS, vec(phi.value))
        u = createFaceVariable(mesh, 1)
        for A in (convectionTerm(u), convectionUpwindTerm(u), linearSourceTerm(phi), transientTerm(phi, 0.1)[1])
            @test A isa SparseMatrixCSC && size(A) == size(M)
            @test all(j -> issorted(rowvals(A)[nzrange(A, j)]), axes(A, 2))
        end
    end

    @testset "axes" begin
        x, y, z = mesh3.cellcenters.x, mesh3.cellcenters.y, mesh3.cellcenters.z
        phi = createCellVariable(mesh3, [2a + 3b + 5c for a in x, b in y, c in z])
        g = gradientTerm(phi)
        @test size.((g.xvalue, g.yvalue, g.zvalue)) == ((4, 4, 5), (3, 5, 5), (3, 4, 6))
        @test all(g.xvalue[2:end-1, :, :] .≈ 2) && all(g.yvalue[:, 2:end-1, :] .≈ 3) && all(g.zvalue[:, :, 2:end-1] .≈ 5)
        @test all(gradientCellTerm(phi).zvalue[:, :, 2:end-1] .≈ 5)
        @test length(mesh3.cellsize.x) == 5 && mesh3.facecenters.z ≈ range(0, 3, 6)
        u = createFaceVariable(mesh2, [1, 2])
        @test all(u.xvalue .== 1) && all(u.yvalue .== 2) && isempty(u.zvalue)
        @test FaceVariable(mesh2, u.xvalue, 2) == u
        @test domainInt(createCellVariable(createMeshSpherical1D(6, 1), 1)) ≈ 4pi / 3
        @test domainInt(createCellVariable(mesh3, 2)) ≈ 12
        @test sum(interiorValues(cellVolume(mesh3))) ≈ 6
    end

    @testset "arithmetic" begin
        a = createCellVariable(mesh2, reshape(1.0:20, 4, 5))
        b = 3 - a / 2
        v, w = a.value, b.value
        for (field, array) in [
            a + b => v + w, a * b - 1 => v .* w .- 1, a^2 => v .^ 2, a^0.5 => sqrt.(v), 2^a => 2 .^ v, -a => -v, abs(b) => abs.(w),
            (a > b) => v .> w, (1 < a) => 1 .< v, ((a > 3) & (b > 0)) => (v .> 3) .& (w .> 0), ((a > 3) | (b > 0)) => (v .> 3) .| (w .> 0),
            !(a > 3) => .!(v .> 3), 1 / (a + 1) => 1 ./ (v .+ 1), exp.(b) => exp.(w), max.(a, b) => max.(v, w), (a .== b) => v .== w,
            @.(2a^3 + exp(b) / a) => @.(2v^3 + exp(w) / v), celleval((x, n) -> n * x, a, 3) => 3v, krw.(a / 20, 0.3, 0.1, 0.2, 2) => krw.(v / 20, 0.3, 0.1, 0.2, 2)]
            @test field isa CellVariable{2} && field.value ≈ array
        end
        u = 2sqrt.(linearMean(a))
        @test u isa FaceVariable && u.yvalue == 2sqrt.(linearMean(a).yvalue)
        @test a == copy(a) && a != b && !(a === copy(a))
        c = copy(a)
        c .= 2 .* a .+ b
        @test c == 2a + b
        c .+= 1
        @test c == 2a + b + 1 && a.value == v
        c.value = 7
        @test all(c.value .== 7)
        @test (@inferred exp.(a) .+ 2) isa CellVariable{2}
        @test_throws ArgumentError a + u
        @test_throws ArgumentError a .* v
        @test_throws ArgumentError a + createCellVariable(createMesh2D(3, 3, 1, 1), 1)
    end

    @testset "input arrays" begin
        values = reshape(1:20, 4, 5)
        expected = Float64.(values)
        for array in (values, expected, view(expected, :, :), permutedims(values)')
            @test interiorValues(createCellVariable(mesh2, array)) == expected
        end
        padded = reshape(1.0:42, 6, 7)
        @test createCellVariable(mesh2, padded).value == padded
        BC = createBC(mesh2)
        BC.left.a = 0; BC.left.b = 1; BC.left.c = 1:5
        phi = createCellVariable(mesh2, 0, BC)
        @test (phi.value[1, 2:6] + phi.value[2, 2:6]) / 2 ≈ 1:5
        @test deepcopy(phi) == phi
    end

    @testset "transient and convection" begin
        mesh = createMesh1D(50, 1)
        BC = createBC(mesh)
        BC.left.a = 0; BC.left.b = 1; BC.left.c = 1
        Mbc, RHSbc = boundaryCondition(BC)
        u = createFaceVariable(mesh, 1)
        phi = createCellVariable(mesh, 0, BC)
        for _ in 1:20
            Mt, RHSt = transientTerm(phi, 0.01)
            Mc, RHSc = convectionTvdTerm(u, phi, "MinMod")
            @test RHSc == convectionTvdRHS(u, phi, "MinMod")
            phi = solvePDE(mesh, Mt + Mc + Mbc, RHSt + RHSc + RHSbc)
        end
        @test abs(domainInt(phi) - 0.2) < 0.01 # inflow during t = 0.2
        @test transientTerm(phi, 0.5, createCellVariable(mesh, 0.3))[1][6, 6] ≈ 0.6
        old = createCellVariable(mesh, 1, BC)
        rate = constantSourceTerm(mesh, 2)
        @test interiorValues(solveExplicitPDE(old, 0.1, rate, BC)) ≈ fill(1.2, 50)
        @test interiorValues(solveExplicitPDE(old, 0.1, rate, BC, createCellVariable(mesh, 2))) ≈ fill(1.1, 50)
        @test interiorValues(ddtTerm(phi, phi - 1, 0.5, BC)) ≈ fill(2, 50)
        @test upwindMean(phi, u).xvalue[3:end] == phi.value[3:end-1]
        @test tvdMean(phi, u).xvalue isa Vector{Float64}
        @test near(divergenceTerm(u), zeros(52))
    end

    libraries = [:automatic; :julia; :eigen; hasMKL() ? [:mkl] : Symbol[]]
    mesh = createMesh2D(40, 30, 1, 1)
    phi, M, RHS = poisson(mesh)

    @testset "solver options: $library, $threads" for library in libraries, threads in 1:2
        setSolverThreads(threads)
        @test near(poisson(mesh; library)[1].value, phi.value)
        if library === :julia
            @test_throws ArgumentError poisson(mesh; library, solver=:iterative)
        else
            @test near(poisson(mesh; library, solver=:iterative, tolerance=1e-12)[1].value, phi.value, 1e-8)
        end
    end

    # Every direct solver gives the same answer to difficult systems.
    @testset "difficult systems: $library" for library in libraries
        closedsystem(mesh) = boundaryCondition(createBC(mesh))[1] - diffusionTerm(createFaceVariable(mesh, 1))
        small = createMesh1D(20, 1)
        closed, closedsmall = closedsystem(mesh), closedsystem(small)
        source = constantSourceTerm(mesh, 1)
        @test_throws ErrorException solvePDE(mesh, closed, source; library)
        @test_throws ErrorException solvePDE(mesh, NaN * M, RHS; library)
        @test_throws ArgumentError solvePDE(small, M, RHS; library)
        @test_throws ArgumentError solvePDE(mesh, M, RHS[1:5]; library)
        b = closedsmall * (1:22)
        @test near(closedsmall * solveLinearSystem(closedsmall, b; library), b) # least squares
        @test solveLinearSystem(M, 0RHS; library) == 0RHS
        solver = PDESolver(; library)
        for factor in (1, 2, 0)
            @test near(solvePDE(solver, mesh, M, factor * RHS).value, factor * phi.value)
        end
        @test factorizationCount(solver) == 1
        for reaction in (2.0, 5.0)
            changed = M + linearSourceTerm(mesh, reaction)
            @test near(solvePDE(solver, mesh, changed, RHS).value, solvePDE(mesh, changed, RHS).value)
        end
        @test factorizationCount(solver) == 3
        usesSparseLU = library === :eigen
        @test analysisCount(solver) == (usesSparseLU ? 0 : 1)
        @test_throws ErrorException solvePDE(solver, mesh, closed, source)
        changed = copy(M) # a matrix that is changed in place must be noticed
        @test near(solveLinearSystem(solver, changed, RHS), vec(phi.value))
        nonzeros(changed) .*= 1 .+ (1:nnz(M)) ./ 1e3
        @test near(solveLinearSystem(solver, changed, RHS), changed \ RHS)
        @test near(solvePDE(deepcopy(solver), mesh, M, RHS).value, phi.value)
    end

    @testset "coupled equations" begin
        identity = linearSourceTerm(mesh, 1)
        empty = boundaryCondition(createBC(mesh))[1]
        p, s = solveBlockPDE(mesh, [M 0M; -identity identity+empty], [RHS; 0RHS])
        @test near(p.value, phi.value) && near(interiorValues(s), interiorValues(phi))
        @test length(solveBlockPDE(PDESolver(), mesh, M, RHS)) == 1
    end

    @testset "errors" begin
        one = createCellVariable(mesh2, 1)
        for call in (
            () -> createMesh1D(0, 1), () -> createMesh1D(2.5, 1), () -> createMesh2D(3, 3, 1, -1), () -> createMesh1D([0, 2, 1]),
            () -> createMesh1D([1]), () -> createMesh1D([0, NaN]), () -> createCellVariable(mesh2, ones(5, 4)),
            () -> tvdMean(one, createFaceVariable(mesh2, 1), "unknown"), () -> setSolverThreads(0), () -> solvePDE(mesh, M, RHS; library=:unknown),
            () -> harmonicMean(createCellVariable(mesh2, resize!([1.0], 2))), () -> createFaceVariable(mesh2, [1]),
            () -> upwindMean(phi, createFaceVariable(mesh2, 1)), () -> splitCells(mesh, ones(3)))
            @test_throws ArgumentError call()
        end
        hasMKL() || @test_throws ArgumentError solvePDE(mesh, M, RHS; library=:mkl)
        @test_throws MethodError solvePDE(mesh, M, RHS; librry=:eigen)
        @test_throws DimensionMismatch createBC(mesh2).left.a = ones(4)
        changed = createCellVariable(createMesh1D(3, 1), 1)
        push!(changed.value, 1)
        @test_throws ArgumentError harmonicMean(changed)
    end

    @testset "physics and output" begin
        sw = range(0, 1, 5)
        @test krw.(sw, 0.3, 0.1, 0.2, 2)[end] == 1
        @test pc_drain(0.5, 1e5, 0.1, 2) == pc_drain(0.5, 1e5, 0.1, 2, 1e7) > 0
        k = field2d(6, 4, 1e-12, 0.5, 0.2, 0.2)
        @test size(k) == (6, 4) && k != field2d(6, 4, 1e-12, 0.5, 0.2, 0.2; seed=2) && size(field2d(ones(6, 4), 1, 0.5, 0.2, 0.2)) == (6, 4)
        if hasFluidProperties()
            @test IF97.psat_T(300) ≈ 0.353658941e-2
            @test IF97.mu_pT(1, 300) ≈ 8.5e-4 rtol = 0.01
            V = CFVTool.V_given_TPN(300, 1e5)
            @test CFVTool.P_given_TVN(300, V) ≈ 1e5
            @test V ≈ 1 / CFVTool.CO2GasDensity(300, 1e5)
            @test CFVTool.V_given_TPN(280, 4.2e6; phase=:liquid) < CFVTool.V_given_TPN(280, 4.2e6; phase=:vapour)
            @test 0 < CFVTool.DuanSun(320, 1e7).m_CO2 < 2
            @test CFVTool.ViscosityCO2Water(300, 1e6, 0.01).mu_water ≈ 8.5e-4 rtol = 0.01
        else
            @test_throws ErrorException IF97.psat_T(300)
        end
        mktempdir() do folder
            for format in (:ascii, :binary)
                path = joinpath(folder, "φ.vtu")
                exportVtu(mesh, phi, path; format)
                @test occursin("UnstructuredGrid", read(path, String))
            end
            @test_throws "ø\" does not exist" exportVtu(mesh, phi, joinpath(folder, "ø", "phi.vtu"))
        end
    end
end
