# Fields: one value per cell, one value per face, and one vector per cell

"Fields support `2phi + 1` and, like arrays, functions with a dot: `exp.(phi)`, `@. K0 * (phi / 0.2)^3`."
abstract type Field{N} end

"One value per cell. `value` has ghost cells around the domain: its size is `mesh.dims .+ 2`."
struct CellVariable{N} <: Field{N}
    domain::MeshStructure{N}
    value::Array{Float64,N}
    function CellVariable{N}(mesh::MeshStructure{N}, value::Array{Float64,N}) where {N}
        size(value) == mesh.dims .+ 2 || throw(ArgumentError("the cell field needs the size $(mesh.dims .+ 2)"))
        return new{N}(mesh, value)
    end
end

"One value per face. `xvalue` has the faces normal to the first axis, `yvalue` and `zvalue` those of the others."
struct FaceVariable{N} <: Field{N}
    domain::MeshStructure{N}
    xvalue::Array{Float64,N}
    yvalue::Array{Float64,N}
    zvalue::Array{Float64,N}
    FaceVariable{N}(mesh, x, y, z) where {N} = new{N}(mesh, x, y, z)
end

"One vector per cell, without ghost cells: `xvalue`, `yvalue` and `zvalue`."
struct CellVector{N} <: Field{N}
    domain::MeshStructure{N}
    xvalue::Array{Float64,N}
    yvalue::Array{Float64,N}
    zvalue::Array{Float64,N}
    CellVector{N}(mesh, x, y, z) where {N} = new{N}(mesh, x, y, z)
end

"Arrays of a field."
parts(f::CellVariable) = (f.value,)
parts(f::Union{FaceVariable,CellVector}) = (f.xvalue, f.yvalue, f.zvalue)

"Size of each array of a field on this mesh. Axes that the mesh does not have are empty."
shapes(::Type{<:CellVariable}, mesh) = (mesh.dims .+ 2,)
shapes(::Type{<:FaceVariable}, mesh::MeshStructure{N}) where {N} =
    ntuple(axis -> axis <= N ? ntuple(i -> mesh.dims[i] + (i == axis), Val(N)) : ntuple(_ -> 0, Val(N)), Val(3))
shapes(::Type{<:CellVector}, mesh::MeshStructure{N}) where {N} =
    ntuple(axis -> axis <= N ? mesh.dims : ntuple(_ -> 0, Val(N)), Val(3))

"Field without values yet."
blank(::Type{T}, mesh::MeshStructure{N}) where {T<:Field,N} =
    T{N}(mesh, map(shape -> Array{Float64,N}(undef, shape), shapes(T, mesh))...)
Base.similar(f::T) where {N,T<:Field{N}} = T(f.domain, map(similar, parts(f))...)
Base.copy(f::T) where {N,T<:Field{N}} = T(f.domain, map(copy, parts(f))...)

"`phi.value = 5` sets all values, like `phi.value .= 5`."
Base.setproperty!(f::Field, name::Symbol, value) = (getproperty(f, name) .= value; value)

function CField(f::T) where {N,T<:Field{N}}
    map(size, parts(f)) == shapes(T, f.domain) || throw(ArgumentError("an array of the field has the wrong size"))
    addresses = map(pointer, parts(f))
    return CField(CMesh(f.domain), ntuple(i -> i <= length(addresses) ? addresses[i] : Ptr{Float64}(C_NULL), 3))
end

Base.show(io::IO, f::Field) = print(io, nameof(typeof(f)), " on ", join(f.domain.dims, " x "), " cells")

"""
    createCellVariable(mesh, value)
    createCellVariable(mesh, value, BC)

Cell field from a number, or from an array of the size `mesh.dims`, or `mesh.dims .+ 2` with ghost cells.
`BC` sets the ghost cells (default: zero gradient).
"""
createCellVariable(mesh::MeshStructure, value::Real, BC=nothing) =
    createCellVariable(mesh, fill(Float64(value), mesh.dims), BC)

function createCellVariable(mesh::MeshStructure, values::AbstractArray{<:Real}, BC=nothing)
    padded = size(values) == mesh.dims .+ 2
    padded || size(values) == mesh.dims ||
        throw(ArgumentError("createCellVariable: the values need the size $(mesh.dims), or $(mesh.dims .+ 2) with ghost cells"))
    BC === nothing || BC.domain.dims == mesh.dims ||
        throw(ArgumentError("createCellVariable: the boundary conditions belong to another mesh"))
    phi = blank(CellVariable, mesh)
    check(@ccall library.cfv_createCellVariable(phi::Ptr{CField}, collect(Float64, values)::Ptr{Float64}, padded::Int64,
        BC::Ptr{CBoundary})::Cint)
    return phi
end

function components(::Type{T}, mesh::MeshStructure{N}, values) where {T,N}
    length(values) >= N || throw(ArgumentError("one value per axis is needed"))
    f = blank(T, mesh)
    for axis in 1:N
        parts(f)[axis] .= values[axis]
    end
    return f
end

"""
    createFaceVariable(mesh, value)
    createFaceVariable(mesh, [x, y, z])

Face field with the same value everywhere, or with one value per axis, such as a velocity.
"""
createFaceVariable(mesh::MeshStructure, value::Real) = components(FaceVariable, mesh, (value, value, value))
createFaceVariable(mesh::MeshStructure, values) = components(FaceVariable, mesh, values)

"""
    FaceVariable(mesh, x, y=0, z=0)

Face field from a number or an array for each axis.
"""
FaceVariable(mesh::MeshStructure, x, y=0.0, z=0.0) = components(FaceVariable, mesh, (x, y, z))

"""
    createCellVector(mesh, x, y=0, z=0)

One vector per cell, from a number or an array for each axis.
"""
createCellVector(mesh::MeshStructure, x, y=0.0, z=0.0) = components(CellVector, mesh, (x, y, z))

"Values without ghost cells, as a new array of the size `mesh.dims`."
interiorValues(phi::CellVariable) = phi.value[map(n -> 2:n+1, phi.domain.dims)...]

"Volume of every cell."
function cellVolume(mesh::MeshStructure)
    volume = blank(CellVariable, mesh)
    check(@ccall library.cfv_cellVolume(volume::Ptr{CField})::Cint)
    return volume
end

"Integral over the domain."
function domainInt(phi::CellVariable)
    result = Ref(0.0)
    check(@ccall library.cfv_domainInt(phi::Ptr{CField}, result::Ptr{Float64})::Cint)
    return result[]
end

for (name, result, text) in (
    (:harmonicMean, FaceVariable, "Harmonic average on the faces, for diffusion coefficients."),
    (:arithmeticMean, FaceVariable, "Average on the faces, weighted with the cell size."),
    (:geometricMean, FaceVariable, "Geometric average on the faces."),
    (:linearMean, FaceVariable, "Linear interpolation to the faces."),
    (:gradientTerm, FaceVariable, "Gradient on the faces."),
    (:gradientCellTerm, CellVector, "Gradient in the cells."))
    symbol = Symbol(:cfv_, name)
    @eval begin
        @doc $text function $name(phi::CellVariable)
            f = blank($result, phi.domain)
            check(@ccall library.$symbol(phi::Ptr{CField}, f::Ptr{CField})::Cint)
            return f
        end
    end
end

"`upwindMean(phi, u)`: value of the upstream cell on the faces."
function upwindMean(phi::CellVariable, u::FaceVariable)
    samemesh(phi, u)
    f = blank(FaceVariable, phi.domain)
    check(@ccall library.cfv_upwindMean(phi::Ptr{CField}, u::Ptr{CField}, f::Ptr{CField})::Cint)
    return f
end

"""`tvdMean(phi, u, limiter="SUPERBEE")`: face values with a flux limiter."""
function tvdMean(phi::CellVariable, u::FaceVariable, limiter::AbstractString="SUPERBEE")
    samemesh(phi, u)
    f = blank(FaceVariable, phi.domain)
    check(@ccall library.cfv_tvdMean(phi::Ptr{CField}, u::Ptr{CField}, limiter::Cstring, f::Ptr{CField})::Cint)
    return f
end

function samemesh(first, others...)
    for f in others
        f.domain.dims == first.domain.dims || throw(ArgumentError("the fields have different meshes"))
    end
end
