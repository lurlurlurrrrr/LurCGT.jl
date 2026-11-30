using LurCGT
using SparseArrayKit
using TensorOperations
using LinearAlgebra
using SparseArrays
using Random
using StatsBase
using Test
using TOML
using SQLite
using DBInterface

include("cases/test_utils.jl")
include("sqlite_cleanup.jl")

include("cases/test_package.jl")
include("cases/test_crystal_seeds.jl")
include("cases/test_crystal_coordinates.jl")
include("cases/test_crystal_recipes.jl")
include("cases/test_crystal_components.jl")
include("cases/test_runtime_integration.jl")
include("cases/test_cgt_operations.jl")
include("cases/test_irrep_dimensions.jl")
include("cases/test_symbol_identities.jl")
