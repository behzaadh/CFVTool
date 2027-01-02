# Terms of the equation

for (name, text) in (
    (:diffusionTerm, "`diffusionTerm(D)`: matrix of div(D grad phi). In an equation it usually has a minus sign."),
    (:convectionTerm, "`convectionTerm(u)`: matrix of div(u phi), central differences."),
    (:convectionUpwindTerm, "`convectionUpwindTerm(u)`: matrix of div(u phi), upwind."))
    symbol = Symbol(:cfv_, name)
    @eval @doc $text $name(f::FaceVariable) =
        newmatrix(p -> @ccall library.$symbol(f::Ptr{CField}, p::Ptr{Ptr{Cvoid}})::Cint)
end

"""
    M, RHS = convectionTvdTerm(u, phi, limiter="SUPERBEE")

Matrix and right-hand side of div(u phi) with a flux limiter.
"""
function convectionTvdTerm(u::FaceVariable, phi::CellVariable, limiter::AbstractString="SUPERBEE")
    samemesh(u, phi)
    RHS = zeros(unknowns(phi.domain))
    M = newmatrix(p -> @ccall library.cfv_convectionTvdTerm(u::Ptr{CField}, phi::Ptr{CField}, limiter::Cstring,
        p::Ptr{Ptr{Cvoid}}, RHS::Ptr{Float64})::Cint)
    return M, RHS
end

"""`convectionTvdRHS(u, phi, limiter="SUPERBEE")`: right-hand side of [`convectionTvdTerm`](@ref)."""
function convectionTvdRHS(u::FaceVariable, phi::CellVariable, limiter::AbstractString="SUPERBEE")
    samemesh(u, phi)
    RHS = zeros(unknowns(phi.domain))
    check(@ccall library.cfv_convectionTvdRHS(u::Ptr{CField}, phi::Ptr{CField}, limiter::Cstring, RHS::Ptr{Float64})::Cint)
    return RHS
end

"""
    M, RHS = transientTerm(phi_old, dt, alfa=1)

Matrix and right-hand side of alfa * dphi/dt. `alfa` is a number or a cell field.
"""
function transientTerm(old::CellVariable, dt::Real, alfa::CellVariable)
    samemesh(old, alfa)
    RHS = zeros(unknowns(old.domain))
    M = newmatrix(p -> @ccall library.cfv_transientTerm(old::Ptr{CField}, dt::Cdouble, alfa::Ptr{CField},
        p::Ptr{Ptr{Cvoid}}, RHS::Ptr{Float64})::Cint)
    return M, RHS
end
transientTerm(old::CellVariable, dt::Real, alfa::Real=1.0) = transientTerm(old, dt, createCellVariable(old.domain, alfa))

"""
    linearSourceTerm(k)
    linearSourceTerm(mesh, k)

Matrix of k * phi, where `k` is a cell field, or a number for the whole mesh.
"""
linearSourceTerm(k::CellVariable) =
    newmatrix(p -> @ccall library.cfv_linearSourceTerm(k::Ptr{CField}, p::Ptr{Ptr{Cvoid}})::Cint)
linearSourceTerm(mesh::MeshStructure, k) = linearSourceTerm(createCellVariable(mesh, k))

"""
    constantSourceTerm(s)
    constantSourceTerm(mesh, s)

Right-hand side of a source `s`, which is a cell field, or a number for the whole mesh.
"""
function constantSourceTerm(s::CellVariable)
    RHS = zeros(unknowns(s.domain))
    check(@ccall library.cfv_constantSourceTerm(s::Ptr{CField}, RHS::Ptr{Float64})::Cint)
    return RHS
end
constantSourceTerm(mesh::MeshStructure, s) = constantSourceTerm(createCellVariable(mesh, s))

"`divergenceTerm(F)`: divergence of a flux on the faces, as a right-hand side."
function divergenceTerm(F::FaceVariable)
    RHS = zeros(unknowns(F.domain))
    check(@ccall library.cfv_divergenceTerm(F::Ptr{CField}, RHS::Ptr{Float64})::Cint)
    return RHS
end

"`ddtTerm(phi, phi_old, dt, BC)`: the cell field (phi - phi_old) / dt."
function ddtTerm(phi::CellVariable, old::CellVariable, dt::Real, BC::BoundaryCondition)
    samemesh(phi, old, BC)
    rate = blank(CellVariable, phi.domain)
    check(@ccall library.cfv_ddtTerm(phi::Ptr{CField}, old::Ptr{CField}, dt::Cdouble, BC::Ptr{CBoundary}, rate::Ptr{CField})::Cint)
    return rate
end

"`RhieChow(U, V, U_aP, V_aP, P, dPdx, dPdy)`: face velocities without pressure oscillations."
function RhieChow(U::CellVariable, V::CellVariable, U_aP::CellVariable, V_aP::CellVariable, P::CellVariable,
    dPdx::CellVariable, dPdy::CellVariable)
    samemesh(U, V, U_aP, V_aP, P, dPdx, dPdy)
    f = blank(FaceVariable, U.domain)
    check(@ccall library.cfv_RhieChow(U::Ptr{CField}, V::Ptr{CField}, U_aP::Ptr{CField}, V_aP::Ptr{CField}, P::Ptr{CField},
        dPdx::Ptr{CField}, dPdy::Ptr{CField}, f::Ptr{CField})::Cint)
    return f
end
