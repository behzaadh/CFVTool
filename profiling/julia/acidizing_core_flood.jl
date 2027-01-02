# The simulation of ../acidizing_core_flood.hpp in Julia, to compare two packages:
#
#   julia acidizing_core_flood.jl <package> <solver> <threads> [largest number of steps]
#
#   package  jfvtool   original package, written in Julia
#            cfvtool   Julia interface of CFVTool, calculated in C++
#   solver   julia     solver of Julia (UMFPACK): the only one of jfvtool, and the default of cfvtool without MKL
#            mkl       direct solver of Intel oneMKL (PARDISO), the default of cfvtool with MKL
#            eigen     direct solver of Eigen (SparseLU)
#            bicgstab  iterative solver of Eigen
#
# The result is added to results.csv, except for runs with a largest number of steps. Both packages run
# exactly the code below. The chosen package must be available; see ../README.md.

using LinearAlgebra, Printf

"The first `count` random numbers of `std::mt19937`, which C++ and MATLAB use too."
function mersennetwister(count)
    state = Vector{UInt32}(undef, 624)
    state[1] = 5489
    for i in 2:624
        state[i] = 0x6c078965 * (state[i-1] ⊻ (state[i-1] >> 30)) + UInt32(i - 1)
    end
    position = 624
    function next()
        if position == 624
            for i in 1:624
                y = (state[i] & 0x80000000) | (state[i%624+1] & 0x7fffffff)
                state[i] = state[(i+396)%624+1] ⊻ (y >> 1) ⊻ (isodd(y) ? 0x9908b0df : 0x00000000)
            end
            position = 0
        end
        y = state[position+=1]
        y ⊻= y >> 11
        y ⊻= (y << 7) & 0x9d2c5680
        y ⊻= (y << 15) & 0xefc60000
        return y ⊻ (y >> 18)
    end
    return [((next() >> 5) * 67108864.0 + (next() >> 6)) / 9007199254740992.0 for _ in 1:count]
end

"Run the simulation with the functions of the module `T`. `solvers` are for the pressure and the acid."
function simulate(T::Module, solvers, maxsteps)
    start = time()
    solverseconds = 0.0

    # Units: cm, s, g, darcy, cp and atm. The model is explained in ../acidizing_core_flood.hpp.
    L, H, nx, ny = 15.24, 3.81, 500, 125
    r0, a0, K0, ks, Dm, nu, mu, pExit = 0.001, 50, 0.1, 0.2, 3.6e-5, 0.01, 1, 68
    ShInf, eps0, dEps, beta, gama, alphaOs, lambdaX, lambdaT = 3.66, 0.2, 0.15, 2, 1, 0.5, 0.5, 0.1
    u0, alpha, rhoSolid, cInlet = 0.01, 1.37, 2.71, 0.05
    dt = 0.003L / u0

    permeabilityOf(Eps) = T.cellEval(e -> K0 * (e / eps0)^gama * (e * (1 - eps0) / (eps0 * (1 - e)))^(2beta), Eps)
    radiusOf(Eps, K) = T.cellEval((e, k) -> r0 * sqrt(k * eps0 / (K0 * e)), Eps, K)
    areaOf(Eps, radius) = T.cellEval((e, r) -> a0 * e * r0 / (eps0 * r), Eps, radius)
    massTransfer(radius, speed) = T.cellEval((r, s) -> (ShInf + 0.7sqrt(2r * s / nu) * cbrt(nu / Dm)) * Dm / 2 / r, radius, speed)
    pressureDrop(p) = @views sum(p.value[1, 2:end-1] + p.value[2, 2:end-1] - p.value[end-1, 2:end-1] - p.value[end, 2:end-1]) / 2ny

    mesh = T.createMesh2D(nx, ny, L, H)
    Eps = T.createCellVariable(mesh, eps0 + dEps .- 2dEps * reshape(mersennetwister(nx * ny), nx, ny))
    K = permeabilityOf(Eps)
    radius = radiusOf(Eps, K)
    area = areaOf(Eps, radius)
    kc = massTransfer(radius, T.createCellVariable(mesh, u0))
    c = T.createCellVariable(mesh, 0.0)

    BCp = T.createBC(mesh) # pressure: injection rate on the left, fixed value on the right
    BCp.left.c .= u0
    BCp.right.a .= 0
    BCp.right.b .= 1
    BCp.right.c .= pExit
    BCc = T.createBC(mesh) # acid: total flux on the left, zero gradient on the right
    BCc.left.b .= u0
    BCc.left.c .= u0 * cInlet

    t, steps, initialDrop = 0.0, 0, 0.0
    for step in 1:maxsteps
        steps = step
        # Pressure
        rate = T.cellEval((k, a) -> k * ks / (ks + k) * a, kc, area)
        permeability = T.harmonicMean(K / mu)
        vec(BCp.left.a) .= .-permeability.xvalue[1, :]
        Mbc, RHSbc = T.boundaryConditionTerm(BCp)
        M = Mbc - T.diffusionTerm(permeability)
        RHS = RHSbc - T.constantSourceTerm(c * rate * (alpha / rhoSolid))
        solverseconds += @elapsed p = solvers[1](mesh, M, RHS)
        step == 1 && (initialDrop = pressureDrop(p))
        u = -permeability * T.gradientTerm(p)
        speed = T.createCellVariable(mesh, @views @. sqrt(((u.xvalue[1:end-1, :] + u.xvalue[2:end, :]) / 2)^2 +
                                                          ((u.yvalue[:, 1:end-1] + u.yvalue[:, 2:end]) / 2)^2))

        # Acid concentration
        dispersion = T.harmonicMean(T.cellEval((e, s, r) -> alphaOs * Dm * e + 2lambdaX * s * r, Eps, speed, radius))
        transverse = T.harmonicMean(T.cellEval((e, s, r) -> alphaOs * Dm * e + 2lambdaT * s * r, Eps, speed, radius))
        dispersion.yvalue .= transverse.yvalue
        vec(BCc.left.a) .= .-dispersion.xvalue[1, :]
        Mbc, RHSbc = T.boundaryConditionTerm(BCc)
        Mt, RHSt = T.transientTerm(c, dt, Eps)
        M = Mt + Mbc + T.convectionUpwindTerm(u) - T.diffusionTerm(dispersion) + T.linearSourceTerm(rate)
        solverseconds += @elapsed c = solvers[2](mesh, M, RHSt + RHSbc)
        c.value[c.value.>1] .= cInlet

        # Dissolution, with the mass transfer of the new velocity
        kc = massTransfer(radius, speed)
        Eps = T.cellEval((e, c, a, k) -> e + dt * alpha / rhoSolid * c * a * k * ks / (ks + k), Eps, c, area, kc)
        Eps.value[1, :] .= 0.99 # open space in front of the core
        K = permeabilityOf(Eps)
        radius = radiusOf(Eps, K)
        area = areaOf(Eps, radius)
        kc = massTransfer(radius, speed)

        pressureDrop(p) < initialDrop / 100 && break # breakthrough
        t += dt
    end
    return (; steps, total_s=time() - start, linear_solver_s=solverseconds, pore_volumes=u0 * t / eps0 / L,
        mean_porosity=sum(Eps.value[2:end-1, 2:end-1]) / (nx * ny))
end

const package, solver, threads = ARGS[1], ARGS[2], parse(Int, ARGS[3])
BLAS.set_num_threads(threads)
if package == "cfvtool"
    using CFVTool
    CFVTool.setSolverThreads(threads)
    const options = Dict("julia" => (; library=:julia), "mkl" => (; library=:mkl), "eigen" => (; library=:eigen),
        "bicgstab" => (; solver=:iterative, dropTolerance=1e-4, fillFactor=10))[solver] # settings of ../eigen_iterative_ilut.cpp
    function newsolver()
        kept = CFVTool.PDESolver(; options...)
        return (mesh, M, RHS) -> CFVTool.solvePDE(kept, mesh, M, RHS)
    end
    const T = CFVTool
else
    solver == "julia" || error("JFVTool has only the solver of Julia")
    using JFVTool
    newsolver() = JFVTool.solvePDE
    const T = JFVTool
end

simulate(T, (newsolver(), newsolver()), 2) # Julia compiles the functions when they are first called
short = length(ARGS) > 3
result = simulate(T, (newsolver(), newsolver()), short ? parse(Int, ARGS[4]) : 20000)
@printf("%s, %s, %d thread(s): %.1f s, %.1f s of it in the linear solver, %d steps, mean porosity %.10f\n",
    package, solver, threads, result.total_s, result.linear_solver_s, result.steps, result.mean_porosity)
if !short
    file = joinpath(@__DIR__, "results.csv")
    isfile(file) || write(file, "package,solver,threads,", join(keys(result), ","), "\n")
    open(io -> println(io, join((package, solver, threads, values(result)...), ",")), file, "a")
end
