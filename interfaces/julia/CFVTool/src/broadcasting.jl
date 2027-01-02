# Arithmetic with fields. A broadcast such as `2 .* exp.(phi)` runs once for each array of the field.

struct FieldStyle <: Broadcast.BroadcastStyle end
Base.BroadcastStyle(::Type{<:Field}) = FieldStyle()
Base.BroadcastStyle(::FieldStyle, ::Broadcast.BroadcastStyle) = FieldStyle()
Base.broadcastable(f::Field) = f
Broadcast.instantiate(bc::Broadcast.Broadcasted{FieldStyle}) = bc

"Fields in the arguments of a broadcast."
fieldsof(f::Field) = (f,)
fieldsof(bc::Broadcast.Broadcasted) = fieldsof(bc.args)
fieldsof(::Any) = ()
fieldsof(::Tuple{}) = ()
fieldsof(args::Tuple) = (fieldsof(first(args))..., fieldsof(Base.tail(args))...)

"The same broadcast for array `i` of the fields."
part(f::Field, i) = parts(f)[i]
part(bc::Broadcast.Broadcasted, i) = Broadcast.broadcasted(bc.f, map(a -> part(a, i), bc.args)...)
part(x::AbstractArray{<:Any,0}, i) = x
part(::Union{AbstractArray,Tuple}, i) =
    throw(ArgumentError("a field cannot be combined with an array; use its values, such as phi.value .* array"))
part(x, i) = x

function Base.copy(bc::Broadcast.Broadcasted{FieldStyle})
    return Broadcast.materialize!(similar(first(fieldsof(bc))), bc)
end

function Broadcast.materialize!(target::T, bc::Broadcast.Broadcasted{<:Any}) where {N,T<:Field{N}}
    for f in fieldsof(bc)
        f isa T || throw(ArgumentError("cell fields, face fields and vectors cannot be combined; use a mean such as linearMean"))
        samemesh(target, f)
    end
    foreach(ntuple(identity, Val(length(parts(target))))) do i
        Broadcast.materialize!(parts(target)[i], part(bc, i))
    end
    return target
end

for op in (:+, :-, :*, :/, :^, :<, :<=, :>, :>=)
    @eval begin
        Base.$op(a::Field, b::Field) = broadcast($op, a, b)
        Base.$op(a::Field, b::Real) = broadcast($op, a, b)
        Base.$op(a::Real, b::Field) = broadcast($op, a, b)
    end
end
Base.:^(a::Field, b::Integer) = broadcast(^, a, b)
Base.:-(a::Field) = broadcast(-, a)
Base.:+(a::Field) = copy(a)
Base.abs(a::Field) = broadcast(abs, a)
# Comparisons give 1 and 0. Every other number than 0 counts as true.
Base.:&(a::Field, b::Field) = broadcast((x, y) -> (x != 0) & (y != 0), a, b)
Base.:|(a::Field, b::Field) = broadcast((x, y) -> (x != 0) | (y != 0), a, b)
Base.:!(a::Field) = broadcast(iszero, a)
"Like for arrays, `a == b` is one answer; `a .== b` compares each value."
Base.:(==)(a::T, b::T) where {T<:Field} = a.domain.dims == b.domain.dims && parts(a) == parts(b)
Base.hash(a::Field, h::UInt) = hash(parts(a), h)

"`celleval(f, a, b, ...)` is `f.(a, b, ...)` for cell fields."
celleval(f, args...) = f.(args...)
"`funceval(f, a, b, ...)` is `f.(a, b, ...)` for face fields."
funceval(f, args...) = f.(args...)
