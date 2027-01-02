# Calls of the C++ library. The structures have a twin in cfvtool_julia.cpp.

const library = joinpath(dirname(@__DIR__), "lib", "libcfvtool_julia")

struct CMesh
    dimension::Float64
    cells::NTuple{3,Int64}
    faces::NTuple{3,Ptr{Float64}}
end

struct CField
    mesh::CMesh
    values::NTuple{3,Ptr{Float64}}
end

struct CSide
    a::Ptr{Float64}
    b::Ptr{Float64}
    c::Ptr{Float64}
    periodic::Int64
end

struct CBoundary
    mesh::CMesh
    sides::NTuple{6,CSide}
end

struct CMatrix
    rows::Int64
    columns::Int64
    starts::Ptr{Int64}
    indices::Ptr{Int64}
    values::Ptr{Float64}
end

# `@ccall f(x::Ptr{CField})` calls cconvert(Ptr{CField}, x) and keeps its result alive during the call.
# So the result holds the Julia object, whose arrays the structure points to.
const CStructure = Union{CMesh,CField,CBoundary,CMatrix}
Base.cconvert(::Type{Ptr{C}}, x) where {C<:CStructure} = (x, Ref(C(x)))
Base.cconvert(::Type{Ptr{C}}, x::Union{Nothing,Ptr}) where {C<:CStructure} = x === nothing ? Ptr{C}(C_NULL) : x
Base.unsafe_convert(::Type{Ptr{C}}, x::Tuple{Any,Base.RefValue{C}}) where {C<:CStructure} =
    Base.unsafe_convert(Ptr{C}, x[2])

"Throw the error that a C++ function has reported with its return value."
function check(code)
    code == 0 && return nothing
    message = unsafe_string(@ccall library.cfv_lastError()::Cstring)
    throw(code == 1 ? ArgumentError(message) : ErrorException(message))
end

"Run `f(pointer)`, which creates a matrix in C++, and move the matrix to Julia."
function newmatrix(f)
    created = Ref{Ptr{Cvoid}}(C_NULL)
    check(f(created))
    size = zeros(Int64, 3)
    @ccall library.cfv_matrixSize(created[]::Ptr{Cvoid}, size::Ptr{Int64})::Cvoid
    rows, columns, count = size
    starts, indices, values = Vector{Int64}(undef, columns + 1), Vector{Int64}(undef, count), Vector{Float64}(undef, count)
    @ccall library.cfv_moveMatrix(created[]::Ptr{Cvoid}, starts::Ptr{Int64}, indices::Ptr{Int64}, values::Ptr{Float64})::Cvoid
    return SparseMatrixCSC{Float64,Int64}(rows, columns, starts, indices, values)
end

function __init__()
    # Windows searches the PATH for the DLLs of oneMKL and OpenMP. CMake writes their folders to this file.
    folders = filter(isdir, readlines(joinpath(dirname(library), "runtime_folders.txt")))
    if Sys.iswindows() && !isempty(folders)
        ENV["PATH"] = join([folders; get(ENV, "PATH", "")], ';')
    end
    for (name, address) in numberfunctions
        address[] = @ccall library.cfv_function(name::Cstring)::Ptr{Cvoid}
    end
end
