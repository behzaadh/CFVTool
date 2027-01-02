# Linear solvers

"""
    SolverOptions(; solver=:direct, library=:automatic, ...)

Choice of the linear solver. [`solvePDE`](@ref) takes the same keywords.

- `solver`: `:direct` or `:iterative`
- `library`: `:automatic`, `:mkl`, `:julia` or `:eigen`. The direct solver of `:automatic` is PARDISO if the
  package is built with Intel oneMKL, and otherwise the one of Julia (UMFPACK). `:eigen` is slower on large
  meshes. For the iterative solver, `:automatic` is Eigen.

Only for the iterative solver:

- `preconditioner`: `:ILUT` or `:diagonal`
- `tolerance`: relative residual; `:mkl` needs 1e-12 on difficult systems
- `maxIterations`, `dropTolerance`, `fillFactor`, `restart`
"""
Base.@kwdef struct SolverOptions
    solver::Symbol = :direct
    library::Symbol = :automatic
    preconditioner::Symbol = :ILUT
    tolerance::Float64 = 1e-10
    maxIterations::Int = 10000
    dropTolerance::Float64 = 1e-3
    fillFactor::Int = 5
    restart::Int = 200
end

struct COptions
    iterative::Int64
    library::Int64
    diagonal::Int64
    maxIterations::Int64
    fillFactor::Int64
    restart::Int64
    tolerance::Float64
    dropTolerance::Float64
end

"Position of an option in the list of allowed values, from 0."
function choice(name, value, allowed)
    i = findfirst(==(value), allowed)
    i === nothing && throw(ArgumentError("unknown $name :$value; choose one of $(join(repr.(allowed), ", "))"))
    return i - 1
end

function COptions(o::SolverOptions)
    iterative = choice("solver", o.solver, (:direct, :iterative))
    library = choice("library", o.library, (:automatic, :eigen, :mkl, :julia))
    iterative == 1 && library == 3 && throw(ArgumentError("library :julia has no iterative solver; choose :eigen or :mkl"))
    return COptions(iterative, library % 3, choice("preconditioner", o.preconditioner, (:ILUT, :diagonal)), o.maxIterations,
        o.fillFactor, o.restart, o.tolerance, o.dropTolerance)
end

"""
    solver = PDESolver(; solver=:direct, library=:automatic, ...)

Solver to keep during a simulation, one for each equation. Then, in every time step:

    phi = solvePDE(solver, mesh, M, RHS)

The direct solvers then factorize a matrix only if it has changed, and analyse the positions of the nonzero
entries only once. `factorizationCount(solver)` and `analysisCount(solver)` tell how often. Do not use one
solver in two tasks at the same time.
"""
mutable struct PDESolver
    const options::SolverOptions
    const usesJulia::Bool
    handle::Ptr{Cvoid}
    matrix::Union{Nothing,SparseMatrixCSC{Float64,Int64}} # last matrix that Julia has factorized, and its factors
    factors::Union{Nothing,UMFPACK.UmfpackLU{Float64,Int64}}
    analyses::Int # by Julia
    factorizations::Int
    function PDESolver(options::SolverOptions)
        handle = Ref{Ptr{Cvoid}}(C_NULL)
        check(@ccall library.cfv_createSolver(Ref(COptions(options))::Ptr{COptions}, handle::Ptr{Ptr{Cvoid}})::Cint)
        usesJulia = options.solver === :direct && (options.library === :julia || (options.library === :automatic && !hasMKL()))
        solver = new(options, usesJulia, handle[], nothing, nothing, 0, 0)
        return finalizer(s -> @ccall(library.cfv_deleteSolver(s.handle::Ptr{Cvoid})::Cvoid), solver)
    end
end
PDESolver(; options...) = PDESolver(SolverOptions(; options...))
Base.deepcopy_internal(solver::PDESolver, ::IdDict) = PDESolver(solver.options) # the C++ solver has one owner
Base.show(io::IO, solver::PDESolver) = print(io, "PDESolver with ", solver.options)

function counts(solver::PDESolver)
    result = zeros(Int64, 2)
    GC.@preserve solver @ccall library.cfv_solverCounts(solver.handle::Ptr{Cvoid}, result::Ptr{Int64})::Cvoid
    return result
end
"How often a direct solver has analysed the positions of the nonzero entries; 0 for SparseLU and the iterative solvers."
analysisCount(solver::PDESolver) = solver.analyses + counts(solver)[1]
"How often a direct solver has factorized a matrix; 0 for the iterative solvers."
factorizationCount(solver::PDESolver) = solver.factorizations + counts(solver)[2]

CMatrix(M::SparseMatrixCSC{Float64,Int64}) = CMatrix(M.m, M.n, pointer(M.colptr), pointer(M.rowval), pointer(M.nzval))

"""
    x = solveLinearSystem(M, RHS; options...)
    x = solveLinearSystem(solver, M, RHS)

Solve M x = RHS. The options are those of [`SolverOptions`](@ref).
"""
function solveLinearSystem(solver::PDESolver, M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real})
    length(RHS) == size(M, 1) || throw(ArgumentError("the matrix has $(size(M, 1)) rows, but the right-hand side $(length(RHS)) values"))
    matrix = convert(SparseMatrixCSC{Float64,Int64}, M)
    b = convert(Vector{Float64}, RHS)
    if solver.usesJulia
        x = solvewithjulia(solver, matrix, b)
        x === nothing || return x
    end
    x = zeros(size(M, 2))
    GC.@preserve solver check(@ccall library.cfv_solve(solver.handle::Ptr{Cvoid}, matrix::Ptr{CMatrix}, b::Ptr{Float64}, x::Ptr{Float64})::Cint)
    return x
end
solveLinearSystem(M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real}; options...) =
    solveLinearSystem(PDESolver(; options...), M, RHS)

"""
Solution with the sparse solver of Julia. It is `nothing` if the result is not accurate: then the caller uses
the C++ library, which finds a least-squares solution of a small singular system and explains other problems.
"""
function solvewithjulia(solver::PDESolver, M, b)
    size(M, 1) == size(M, 2) || return nothing
    last = solver.matrix
    samepositions = last !== nothing && M.colptr == last.colptr && rowvals(M) == rowvals(last)
    if !samepositions || nonzeros(M) != nonzeros(last)
        solver.matrix = nothing # in case the factorization fails
        if samepositions
            lu!(solver.factors, M; check=false)
        else
            solver.factors = lu(M; check=false)
            solver.analyses += 1
        end
        solver.factorizations += 1
        issuccess(solver.factors) || return nothing
        solver.matrix = copy(M)
    end
    x = solver.factors \ b

    # The test of the library: residual of the equations after scaling each to a largest coefficient of 1.
    largest = zeros(size(M, 1))
    for (row, value) in zip(rowvals(M), nonzeros(M))
        largest[row] = max(largest[row], abs(value))
    end
    accurate = norm((M * x .- b) ./ largest) <= 1e-6 * norm(b ./ largest)
    return accurate ? x : nothing
end

"""
    phi = solvePDE(mesh, M, RHS; options...)
    phi = solvePDE(solver, mesh, M, RHS)

Solve M phi = RHS and return phi as a cell field. The options are those of [`SolverOptions`](@ref), for
example `solver=:iterative`. In a time loop, keep a [`PDESolver`](@ref).
"""
function solvePDE(solver::PDESolver, mesh::MeshStructure, M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real})
    size(M, 2) == unknowns(mesh) ||
        throw(ArgumentError("the matrix has $(size(M, 2)) columns, but the mesh $(unknowns(mesh)) cells with ghost cells"))
    return only(splitCells(mesh, solveLinearSystem(solver, M, RHS)))
end
solvePDE(mesh::MeshStructure, M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real}; options...) =
    solvePDE(PDESolver(; options...), mesh, M, RHS)

"""
    p, s = solveBlockPDE(mesh, [M11 M12; M21 M22], [b1; b2]; options...)
    p, s = solveBlockPDE(solver, mesh, M, RHS)

Solve coupled equations; returns one cell field per unknown.
"""
solveBlockPDE(solver::PDESolver, mesh::MeshStructure, M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real}) =
    splitCells(mesh, solveLinearSystem(solver, M, RHS))
solveBlockPDE(mesh::MeshStructure, M::SparseMatrixCSC{<:Real}, RHS::AbstractVector{<:Real}; options...) =
    splitCells(mesh, solveLinearSystem(M, RHS; options...))

"`splitCells(mesh, x)`: split the solution of coupled equations into one cell field per unknown."
function splitCells(mesh::MeshStructure{N}, x::AbstractVector{<:Real}) where {N}
    n = unknowns(mesh)
    length(x) > 0 && length(x) % n == 0 || throw(ArgumentError("splitCells: the solution has $(length(x)) values, which is no multiple of $n"))
    return [CellVariable{N}(mesh, reshape(Float64.(x[k+1:k+n]), mesh.dims .+ 2)) for k in 0:n:length(x)-1]
end

"""
    solveExplicitPDE(phi_old, dt, RHS, BC)
    solveExplicitPDE(phi_old, dt, RHS, BC, alfa)

Explicit step: phi_old + dt * RHS, or phi_old + dt * RHS / alfa with a cell field `alfa`.
"""
function solveExplicitPDE(old::CellVariable, dt::Real, RHS::AbstractVector{<:Real}, BC::BoundaryCondition, alfa=nothing)
    samemesh(old, BC, (alfa === nothing ? () : (alfa,))...)
    length(RHS) == unknowns(old.domain) || throw(ArgumentError("solveExplicitPDE: the right-hand side needs one value per cell, with ghost cells"))
    phi = blank(CellVariable, old.domain)
    check(@ccall library.cfv_solveExplicitPDE(old::Ptr{CField}, dt::Cdouble, convert(Vector{Float64}, RHS)::Ptr{Float64}, BC::Ptr{CBoundary},
        alfa::Ptr{CField}, phi::Ptr{CField})::Cint)
    return phi
end

"True if Intel oneMKL was found on this computer. Without it, the direct solver is the one of Julia."
hasMKL() = @ccall(library.cfv_hasMKL()::Cint) != 0
"""
    setMKLFolder(folder)

Folder of the library `mkl_rt` of Intel oneMKL, if it is in an unusual place. Call it before the first solver.
"""
setMKLFolder(folder::AbstractString) = check(@ccall library.cfv_setMKLFolder(folder::Cstring)::Cint)
"True if the package is built with OpenMP."
hasOpenMP() = @ccall(library.cfv_hasOpenMP()::Cint) != 0
"""
    setSolverThreads(threads)

Number of threads of the linear solvers of MKL and Eigen. Use at most the number of physical cores. The
solver of Julia follows `LinearAlgebra.BLAS.set_num_threads` instead.
"""
setSolverThreads(threads::Integer) = check(@ccall library.cfv_setSolverThreads(threads::Int64)::Cint)
