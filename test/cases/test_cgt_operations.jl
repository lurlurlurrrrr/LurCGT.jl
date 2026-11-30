# Compare CGT SVD basis transforms with overlaps calculated from explicit bases
# for random SU2 and SU3 inputs. Repeated-label cases exercise ordering where
# labels alone cannot distinguish legs; general cases vary the split. Separate
# unitarity checks verify that the transforms preserve inner products.
@testset "CGTSVD tests" begin
    test_CGTSVD_sameq_randinput(SU{2}, 5000, 5, 100; verbose=0)
    test_CGTSVD_sameq_randinput(SU{3}, 100000, 2, 50; verbose=0)
    test_CGTSVD_basischange(SU{2}, 5000, 8, 30; verbose=0)
    test_CGTSVD_basischange(SU{3}, 20000, 3, 10; verbose=0)

    test_CGTSVD_unitary_randinput(SU{2}, 5000, 8, 30; verbose=0)
    test_CGTSVD_unitary_randinput(SU{3}, 20000, 3, 10; verbose=0)
end

# Exercise small SU2 QR examples, including trivial legs in different positions.
# The QR transform must be square in the outer-multiplicity space, its bond-sector
# multiplicities must account for that entire space, and both products with its
# transpose must give the identity.
@testset "CGTQR tests" begin
    test_CGTQR_unitary_examples(SU{2}; verbose=0)
end


# Scan source using/import statements and compare the discovered package names
# with Project.toml dependencies, excluding the listed standard libraries.
# This catches external dependencies that happen to be available in a developer's
# environment but would be missing from a clean package installation.
@testset "declared deps cover imports" begin
    project = TOML.parsefile(joinpath(dirname(dirname(@__DIR__)), "Project.toml"))
    declared = Set(keys(get(project, "deps", Dict())))
    stdlibs = Set(["Base64", "Dates", "DelimitedFiles", "Downloads", "FileWatching",
                   "Libdl", "LinearAlgebra", "Logging", "Markdown", "Mmap",
                   "Pkg", "Printf", "Random", "REPL", "Serialization",
                   "SHA", "Sockets", "SparseArrays", "Statistics", "TOML",
                   "Tar", "Test", "UUIDs"])

    imports = imported_packages(joinpath(dirname(dirname(@__DIR__)), "src"))
    undeclared = sort!(collect(setdiff(imports, union(declared, stdlibs))))
    @test isempty(undeclared)
end

function test_Fsym_unitarity(::Type{S}, test_inputs=100, qlimit=4) where S<:NonabelianSymm
    for i in 1:test_inputs
        println("Test #$i started:")
        ins, out, fsym_mat = get_random_Fsymbol_real(S, Float64, qlimit)
        sz = size(fsym_mat, 1)
        @assert fsym_mat * fsym_mat' ≈ Matrix(I, sz, sz) atol=1e-10 rtol=1e-10 "F-symbol is not unitary for input $ins and output $out"
        println("Test #$i passed. Input labels: $ins, output label: $out")
    end
end

function test_Rsym_unitarity(::Type{S}, test_inputs=30, qlimit=4) where S<:NonabelianSymm
    for i in 1:test_inputs
        in, out, rsym_mat = get_random_Rsymbol_real(S, Float64, qlimit)
        sz = size(rsym_mat, 1)
        @assert rsym_mat * rsym_mat' ≈ Matrix(I, sz, sz) atol=1e-10 rtol=1e-10 "R-symbol is not unitary for input $ins and output $out"
        println("Test #$i passed. Input label: $in, output label: $out")
    end
end

# Compare the CGT permutation transform with direct permutation of expanded
# arrays for random SU2 and SU3 cases containing repeated labels. This checks
# both leg ordering and the induced transformation in multiplicity space.
@testset "CGTperm test" begin
    test_CGTperm(SU{2}, 10000, 8, 100; verbose=0)
    test_CGTperm(SU{3}, 500000, 3, 20; verbose=0)
end

# Exercise conjugation when incoming and outgoing label lists coincide. Although
# the labels look unchanged, conjugation can still transform the canonical basis;
# compare the helper's conjugated basis calculation for random SU2 and SU3 cases.
@testset "Conjugation of CGT test (same input and output)" begin
    test_CGT_conj_sameq(SU{3}, 1000, 3, 100, 20; verbose=0)
    test_CGT_conj_sameq(SU{2}, 100, 8, 20, 100; verbose=0)
end

# Exercise general SU2 and SU3 conjugation with different incoming and outgoing
# label lists. The conjugate coupling space must retain its outer multiplicity,
# and the transformed canonical basis must agree with the conjugate-basis
# calculation, covering orientation changes beyond the coincident-label case.
@testset "Conjugation of CGT test" begin
    test_CGT_conj(SU{3}, 500000, 3, 100, 20; verbose=0)
    test_CGT_conj(SU{2}, 5000, 8, 20, 100; verbose=0)
end


# Compare the two reassociation paths in the pentagon identity for random SU2
# and SU3 couplings. Agreement checks consistency of composed F-symbols, which
# individual unitarity checks cannot establish. BigFloat arithmetic is used for
# these comparisons to reduce the influence of floating-point roundoff.
@testset "F-symbol pentagon equation tests" begin
    test_pentagon_randinput(SU{2}, BigFloat, 6, 3000; verbose=0)
    test_pentagon_randinput(SU{3}, BigFloat, 2, 100; verbose=0)
end

# Exercise deterministic one-j shortcut cases before the randomized checks.
# Keep the two-one-j and one-j-result cases separate so a failure identifies
# which interaction disagrees.
@testset "X-symbol special one-j contractions" begin
    # Include distinct contracted irreps, complex dual pairs, and the two
    # independent adjoint channels in SU3's 8 ⊗ 8 → 8 coupling.
    for (S, q, a, b) in (
            (SU{2}, (2,), (1,), (1,)),
            (SU{2}, (2,), (1,), (3,)),
            (SU{2}, (1,), (2,), (1,)),
            (SU{2}, (4,), (2,), (2,)),
            (SU{3}, (1, 0), (1, 0), (1, 0)),
            (SU{3}, (1, 0), (0, 1), (1, 1)),
            (SU{3}, (1, 1), (1, 0), (0, 1)),
            (SU{3}, (2, 0), (0, 1), (0, 1)),
            (SU{3}, (1, 1), (1, 1), (1, 1)))
        @testset "non-one-j inputs producing a one-j result: $S q=$q a=$a b=$b" begin
            test_Xsym_non1j_inputs_1j_result(S, q, a, b; verbose=0)
        end
    end
    # Odd/even SU2 labels exercise half-integer/integer spins, including the
    # reported q=(10,) failure. SU3 includes both members of complex dual pairs.
    for (S, q) in (
            (SU{2}, (1,)), (SU{2}, (2,)), (SU{2}, (3,)),
            (SU{2}, (4,)), (SU{2}, (10,)),
            (SU{3}, (1, 0)), (SU{3}, (0, 1)),
            (SU{3}, (2, 0)), (SU{3}, (0, 2)), (SU{3}, (1, 1)),
            (SU{3}, (2, 1)), (SU{3}, (1, 2)))
        @testset "two one-j inputs: $S q=$q" begin
            test_Xsym_two_1j_contraction(S, q; verbose=0)
        end
        @testset "one-j result: $S q=$q" begin
            test_Xsym_result_is_1j(S, q; verbose=0)
        end
    end
end

# Compare X-symbol generation with the specialized 1j path enabled and disabled
# for random SU2 and SU3 contractions involving a 1j tensor. Both calculations
# must yield the same multiplicity-space coefficients, so the specialized path
# cannot change normalization or contraction conventions.
@testset "X-symbol with 1j tests" begin
    test_Xsym_1j(SU{2}, 1000, 10, 20, 1000; verbose=0)
    test_Xsym_1j(SU{3}, 300000, 3, 100, 20; verbose=0)
end

# Independently assemble the singlet-channel exchange matrix from permuted and
# conjugated coupling blocks for SU2, SU3, and Sp4. Check its one-channel shape
# and normalization, then compare both the normalization factors and raw matrix
# with the cached R-symbol result. This tests more than normalized unitarity.
@testset "R-symbol from 1j tests" begin
    test_rsym_from_1j(SU{2}, 15, 8)
    test_rsym_from_1j(SU{3}, 5, 5)
    test_rsym_from_1j(Sp{4}, 3, 6)
end

