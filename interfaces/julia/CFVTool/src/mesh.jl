# Meshes and boundary conditions

"Values along each axis. Axes that the mesh does not have are empty."
struct Coordinates
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
end

"""
Structured mesh with `N` axes. Make one with `createMesh1D`, `createMesh2D`, ...

- `dims`: number of cells along each axis
- `cellsize`: cell widths, with ghost cells (`.x`, `.y`, `.z`)
- `cellcenters`, `facecenters`: positions
- `dimension`: number of the geometry, for example 2.8 for `createMeshRadial2D`
"""
struct MeshStructure{N}
    dimension::Float64
    dims::NTuple{N,Int}
    cellsize::Coordinates
    cellcenters::Coordinates
    facecenters::Coordinates
end

axes3(f, N) = Coordinates(ntuple(i -> i <= N ? f(i) : Float64[], 3)...)
pointers(c::Coordinates) = (pointer(c.x), pointer(c.y), pointer(c.z))

function MeshStructure(dimension::Float64, faces::NTuple{N,AbstractVector{<:Real}}) where {N}
    all(f -> length(f) >= 2, faces) || throw(ArgumentError("createMesh: at least two face positions are needed per axis"))
    dims = length.(faces) .- 1
    mesh = MeshStructure{N}(dimension, dims, axes3(i -> zeros(dims[i] + 2), N), axes3(i -> zeros(dims[i]), N),
        axes3(i -> collect(Float64, faces[i]), N))
    sizes, centers = mesh.cellsize, mesh.cellcenters
    GC.@preserve sizes centers check(@ccall library.cfv_meshCells(mesh::Ptr{CMesh}, Ref(pointers(sizes))::Ptr{NTuple{3,Ptr{Float64}}},
        Ref(pointers(centers))::Ptr{NTuple{3,Ptr{Float64}}})::Cint)
    return mesh
end

function uniformmesh(dimension::Float64, cells::NTuple{N,Real}, lengths::NTuple{N,Real}) where {N}
    all(n -> isinteger(n) && 1 <= n <= 1e9, cells) ||
        throw(ArgumentError("createMesh: the number of cells must be a positive integer"))
    faces = axes3(i -> zeros(Int(cells[i]) + 1), N)
    GC.@preserve faces check(@ccall library.cfv_uniformFaces(dimension::Cdouble, collect(Float64, cells)::Ptr{Float64},
        collect(Float64, lengths)::Ptr{Float64}, Ref(pointers(faces))::Ptr{NTuple{3,Ptr{Float64}}})::Cint)
    return MeshStructure(dimension, (faces.x, faces.y, faces.z)[1:N])
end

for (name, dimension, N, axes) in (
    (:createMesh1D, 1.0, 1, "x"), (:createMeshCylindrical1D, 1.5, 1, "r"), (:createMeshSpherical1D, 1.8, 1, "r"),
    (:createMesh2D, 2.0, 2, "x, y"), (:createMeshCylindrical2D, 2.5, 2, "r, z"), (:createMeshRadial2D, 2.8, 2, "r, θ"),
    (:createMesh3D, 3.0, 3, "x, y, z"), (:createMeshCylindrical3D, 3.2, 3, "r, θ, z"), (:createMeshSpherical3D, 3.5, 3, "r, θ, φ"))
    @eval begin
        @doc """
            $($name)(cells..., lengths...)
            $($name)(faces...)

        Mesh with the axes $($axes): equal cells, from the number of cells and the length along each axis, or
        cells between the given face positions, one vector per axis.
        """
        $name(numbers::Vararg{Real,$(2N)}) = uniformmesh($dimension, numbers[1:$N], numbers[$(N + 1):end])
        $name(faces::Vararg{AbstractVector{<:Real},$N}) = MeshStructure($dimension, faces)
    end
end

CMesh(mesh::MeshStructure{N}) where {N} =
    CMesh(mesh.dimension, ntuple(i -> i <= N ? mesh.dims[i] : 1, 3), pointers(mesh.facecenters))

"Number of cells with ghost cells, which is the size of a linear system."
unknowns(mesh::MeshStructure) = prod(mesh.dims .+ 2)

"""
One side of the domain: `a * dphi/dx + b * phi = c`, with one value per face. The derivative follows the
axis of the side (x, y or z), not the outward normal. `side.a = 0` and `side.a .= 0` set all values.
"""
mutable struct BoundarySide
    const a::Array{Float64}
    const b::Array{Float64}
    const c::Array{Float64}
    periodic::Bool
end

BoundarySide(shape::Dims) = BoundarySide(ones(shape), zeros(shape), zeros(shape), false)

function Base.setproperty!(side::BoundarySide, name::Symbol, value)
    name === :periodic ? setfield!(side, :periodic, convert(Bool, value)) : (getfield(side, name) .= value)
    return value
end

"Boundary conditions of a mesh. Make one with [`createBC`](@ref)."
struct BoundaryCondition{N}
    domain::MeshStructure{N}
    left::BoundarySide
    right::BoundarySide
    bottom::BoundarySide
    top::BoundarySide
    back::BoundarySide
    front::BoundarySide
end

"""
    createBC(mesh)

Zero gradient on every side. Change it with, for example,
`BC.left.a = 0; BC.left.b = 1; BC.left.c = 5` for the value 5 on the left.
"""
function createBC(mesh::MeshStructure{N}) where {N}
    sides = ntuple(6) do i
        axis = (i + 1) ÷ 2
        across = mesh.dims[filter(!=(axis), 1:N)]
        BoundarySide(axis > N ? (0,) : N == 1 ? (1,) : across)
    end
    return BoundaryCondition{N}(mesh, sides...)
end

sides(BC::BoundaryCondition) = (BC.left, BC.right, BC.bottom, BC.top, BC.back, BC.front)
CSide(s::BoundarySide) = CSide(pointer(s.a), pointer(s.b), pointer(s.c), s.periodic)

function CBoundary(BC::BoundaryCondition)
    for (side, expected) in zip(sides(BC), sides(createBC(BC.domain))), name in (:a, :b, :c)
        size(getfield(side, name)) == size(expected.a) || throw(ArgumentError("a boundary coefficient has the wrong size"))
    end
    return CBoundary(CMesh(BC.domain), map(CSide, sides(BC)))
end

"""
    M, RHS = boundaryCondition(BC)

Matrix and right-hand side of the boundary conditions.
"""
function boundaryCondition(BC::BoundaryCondition)
    RHS = zeros(unknowns(BC.domain))
    M = newmatrix(p -> @ccall library.cfv_boundaryCondition(BC::Ptr{CBoundary}, p::Ptr{Ptr{Cvoid}}, RHS::Ptr{Float64})::Cint)
    return M, RHS
end

Base.show(io::IO, mesh::MeshStructure) = print(io, "MeshStructure with ", join(mesh.dims, " x "), " cells")
