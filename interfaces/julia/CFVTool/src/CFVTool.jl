"""
Finite-volume operators and solvers for convection-diffusion equations. The calculations run in the C++
library CFVTool. Start with `?solvePDE`, or with the example in `interfaces/julia/example.jl`.
"""
module CFVTool

using LinearAlgebra: issuccess, lu, lu!, norm
using SparseArrays: SparseMatrixCSC, UMFPACK, nonzeros, rowvals

export MeshStructure, createMesh1D, createMeshCylindrical1D, createMeshSpherical1D, createMesh2D,
    createMeshCylindrical2D, createMeshRadial2D, createMesh3D, createMeshCylindrical3D, createMeshSpherical3D,
    BoundaryCondition, BoundarySide, createBC, boundaryCondition,
    CellVariable, FaceVariable, CellVector, createCellVariable, createFaceVariable, createCellVector,
    interiorValues, cellVolume, domainInt, celleval, funceval,
    harmonicMean, arithmeticMean, geometricMean, linearMean, upwindMean, tvdMean,
    diffusionTerm, convectionTerm, convectionUpwindTerm, convectionTvdTerm, convectionTvdRHS, transientTerm,
    linearSourceTerm, constantSourceTerm, gradientTerm, gradientCellTerm, divergenceTerm, ddtTerm, RhieChow,
    SolverOptions, PDESolver, solvePDE, solveLinearSystem, solveBlockPDE, splitCells, solveExplicitPDE,
    analysisCount, factorizationCount, setSolverThreads, hasMKL, setMKLFolder, hasOpenMP, hasFluidProperties,
    exportVtu, field2d, sw_normalized, krw, kro, dkrwdsw, dkrodsw, pc_drain, dpc_drain, pc_imb, dpc_imb,
    sw_zero_pc_imb

include("library.jl")
include("mesh.jl")
include("fields.jl")
include("broadcasting.jl")
include("terms.jl")
include("solvers.jl")
include("physics.jl")

# Names of the package JFVTool, for programs that were written for it.
const boundaryConditionTerm = boundaryCondition
const solveLinearPDE = solvePDE
const internalCells = interiorValues
const cellEval = celleval
const faceEval = funceval
const copyCell = copy
export boundaryConditionTerm, solveLinearPDE, internalCells, cellEval, faceEval, copyCell

end
