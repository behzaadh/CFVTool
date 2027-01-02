# Output for ParaView, random fields and functions of numbers

"""
    exportVtu(mesh, phi, path; format=:ascii)

Write a cell field to a `.vtu` file for ParaView. The folder must exist. `format` is `:ascii` or `:binary`.
"""
function exportVtu(mesh::MeshStructure, phi::CellVariable, path::AbstractString; format::Symbol=:ascii)
    mesh.dims == phi.domain.dims || throw(ArgumentError("exportVtu: the field belongs to another mesh"))
    binary = choice("format", format, (:ascii, :binary))
    check(@ccall library.cfv_exportVtu(phi::Ptr{CField}, path::Cstring, binary::Int64)::Cint)
end

"""
    field2d(Nx, Ny, k_avg, V_dp, clx, cly; seed=1)
    field2d(normal, k_avg, V_dp, clx, cly)

Random permeability field with the average `k_avg`, the Dykstra-Parsons coefficient `V_dp` and the
correlation lengths `clx` and `cly`. `normal` is a matrix of standard normal numbers.
"""
function field2d(Nx::Integer, Ny::Integer, k_avg::Real, V_dp::Real, clx::Real, cly::Real; seed::Integer=1)
    1 <= Nx <= 10^9 && 1 <= Ny <= 10^9 || throw(ArgumentError("field2d: the numbers of cells must be positive"))
    k = Matrix{Float64}(undef, Nx, Ny)
    check(@ccall library.cfv_field2d(C_NULL::Ptr{Float64}, Nx::Int64, Ny::Int64, k_avg::Cdouble, V_dp::Cdouble, clx::Cdouble, cly::Cdouble,
        UInt32(seed)::Int64, k::Ptr{Float64})::Cint)
    return k
end
function field2d(normal::AbstractMatrix{<:Real}, k_avg::Real, V_dp::Real, clx::Real, cly::Real)
    Nx, Ny = size(normal)
    k = Matrix{Float64}(undef, Nx, Ny)
    check(@ccall library.cfv_field2d(convert(Matrix{Float64}, normal)::Ptr{Float64}, Nx::Int64, Ny::Int64, k_avg::Cdouble, V_dp::Cdouble,
        clx::Cdouble, cly::Cdouble, 0::Int64, k::Ptr{Float64})::Cint)
    return k
end

"Addresses of the C++ functions of numbers. They are null if the library is built without them."
const numberfunctions = Pair{String,Base.RefValue{Ptr{Cvoid}}}[]

"True if the package is built with `CFVTOOL_ENABLE_FLUID_PROPERTIES`."
hasFluidProperties() = @ccall(library.cfv_function("CO2GasDensity"::Cstring)::Ptr{Cvoid}) != C_NULL

"""
Define `name(args...)`, which calls a C++ function of numbers. An argument `x = 1.0` has a default value.
With `results`, the C++ function writes the results to its last argument.
"""
macro number(text, signature, results=nothing)
    name = signature.args[1]
    arguments = signature.args[2:end]
    names = [a isa Symbol ? a : a.args[1] for a in arguments]
    typed = [a isa Symbol ? :($a::Real) : Expr(:kw, :($(a.args[1])::Real), a.args[2]) for a in arguments]
    types = [:Cdouble for _ in names]
    address = gensym(name)
    call = if results === nothing
        :(ccall(pointer, Cdouble, ($(types...),), $(names...)))
    else
        values = [:(out[$i]) for i in eachindex(results.args)]
        quote
            out = zeros($(length(values)))
            ccall(pointer, Cvoid, ($(types...), Ptr{Float64}), $(names...), out)
            (; $([Expr(:kw, r, v) for (r, v) in zip(results.args, values)]...))
        end
    end
    usage = string("    ", signature, "\n\n", text)
    return esc(quote
        const $address = Ref{Ptr{Cvoid}}(C_NULL)
        push!($(GlobalRef(CFVTool, :numberfunctions)), $(__module__ === CFVTool ? string(name) : string(nameof(__module__), ".", name)) => $address)
        @doc $usage function $name($(typed...))
            pointer = $address[]
            pointer == C_NULL && error("build CFVTool with CFVTOOL_ENABLE_FLUID_PROPERTIES to use this function")
            $call
        end
    end)
end

# Two-phase flow. Use a dot for arrays and fields: krw.(sw, krw0, sor, swc, nw)
@number "Normalized water saturation." sw_normalized(sw, swc, sor)
@number "Relative permeability of water." krw(sw, krw0, sor, swc, nw)
@number "Relative permeability of oil." kro(sw, kro0, sor, swc, no)
@number "Derivative of `krw` with respect to `sw`." dkrwdsw(sw, krw0, sor, swc, nw)
@number "Derivative of `kro` with respect to `sw`." dkrodsw(sw, kro0, sor, swc, no)
@number "Capillary pressure during drainage." pc_drain(sw, pce, swc, labda, pc_max = 1.0e7)
@number "Derivative of `pc_drain` with respect to `sw`." dpc_drain(sw, pce, swc, labda, pc_max = 1.0e7)
@number "Capillary pressure during imbibition." pc_imb(sw, pce, swc, sor, teta, labda, b, pc_max = 1.0e7)
@number "Derivative of `pc_imb` with respect to `sw`." dpc_imb(sw, pce, swc, sor, teta, labda, b, pc_max = 1.0e7)
@number "Saturation at which `pc_imb` is zero." sw_zero_pc_imb(swc, sor, teta, labda, b)

# Fluid properties: call them as CFVTool.CO2GasDensity(T, p)
@number "Molar density of CO2 [mol/m^3]." CO2GasDensity(T, p)
@number "Pressure of N mol CO2 [Pa]." P_given_TVN(T, V, N = 1.0)
@number "Molar enthalpy of CO2 [J/mol]." h_given_TVN(T, V, N = 1.0)
@number "Temperature of CO2 [K]." T_given_hP(h, P)
@number "Solubility of CO2 in water or brine." DuanSun(T, p, m_salt = 0.0) (m_CO2, y_CO2)
@number "Density of water or brine, with and without dissolved CO2." DuanLiquidDensity(T, p, x_CO2, x_salt = 0.0) (rho, rho_brine)
@number "Viscosity of brine with CO2, of water and of brine." ViscosityCO2brine(T, p, x_CO2, m_salt) (mu, mu_water, mu_brine)
@number "Viscosity of water with CO2, and of water." ViscosityCO2Water(T, p, x_CO2) (mu, mu_water, mu_brine)
@number "Density of nitrogen." JacobsenStewart_N2(p, T)
@number "Viscosity of nitrogen [Pa.s]." N2viscosity(p, T)
@number "Volume of N mol CO2 [m^3]." V_given_TPN_number(T, P, N, phase)

"`V_given_TPN(T, P, N=1; phase=:stable)`: volume of N mol CO2 [m^3]. `phase` is `:stable`, `:vapour` or `:liquid`."
V_given_TPN(T::Real, P::Real, N::Real=1.0; phase::Symbol=:stable) =
    V_given_TPN_number(T, P, N, choice("phase", phase, (:stable, :vapour, :liquid)))

"Water and steam. Pressure in MPa, temperature in K, enthalpy in kJ/kg."
module IF97
using ..CFVTool: @number
@number "Saturation pressure [MPa]." psat_T(T)
@number "Saturation temperature [K]." Tsat_p(p)
@number "Slope of the saturation line [K/MPa]." dTsatdpsat_p(p)
@number "Specific volume [m^3/kg]; the density is its inverse." v_pT(p, T)
@number "Specific enthalpy [kJ/kg]." h_pT(p, T)
@number "Dynamic viscosity [Pa.s] (IAPWS 2008, without the critical enhancement)." mu_pT(p, T)
@number "Thermal conductivity [W/m/K] (IAPWS 1985, revised 2008, industrial equation)." k_pT(p, T)
@number "Temperature [K]." T_ph(p, h)
@number "Specific volume [m^3/kg]." v_ph(p, h)
@number "Isobaric heat capacity [kJ/kg/K]; infinite for a mixture of liquid and vapour." cp_ph(p, h)
@number "Dynamic viscosity [Pa.s]; for a mixture at the density of the mixture." mu_ph(p, h)
@number "Thermal conductivity [W/m/K]; for a mixture at the density of the mixture." k_ph(p, h)
@number "Derivative of v with respect to p at constant h [m^3/kg/MPa]." dvdp_ph(p, h)
@number "Derivative of v with respect to h at constant p [m^3/kJ]." dvdh_ph(p, h)
@number "Derivative of T with respect to p at constant h [K/MPa]." dTdp_ph(p, h)
@number "Derivative of the viscosity with respect to p at constant h [Pa.s/MPa]." dmudp_ph(p, h)
@number "Derivative of the viscosity with respect to h at constant p [Pa.s/(kJ/kg)]." dmudh_ph(p, h)
@number "Specific volume of saturated liquid [m^3/kg]." vL_p(p)
@number "Specific volume of saturated vapour [m^3/kg]." vV_p(p)
@number "Enthalpy of saturated liquid [kJ/kg]." hL_p(p)
@number "Enthalpy of saturated vapour [kJ/kg]." hV_p(p)
@number "Derivative of `hL_p` along the saturation line [kJ/kg/MPa]." dhLdp_p(p)
@number "Derivative of `hV_p` along the saturation line [kJ/kg/MPa]." dhVdp_p(p)
end
