# Generate random real F-symbol matrices for SU2 and SU3 and check that each
# matrix times its adjoint is the identity within the helper's 1e-10 tolerances.
# This protects normalization of the associativity change of basis independently
# of the multi-step pentagon consistency checks.
@testset "F-symbol unitarity tests" begin
    test_Fsym_unitarity(SU{3}, 20, 4)
    test_Fsym_unitarity(SU{2}, 100, 10)
end

# Generate random real R-symbol matrices for SU2 and SU3 and compare each
# matrix times its adjoint with the identity at 1e-10 tolerances. Exchange must
# preserve inner products in the coupling space; this complements the separate
# singlet-channel comparison with a direct 1j construction.
@testset "R-symbol unitarity tests" begin
    test_Rsym_unitarity(SU{2}, 30, 10)
    test_Rsym_unitarity(SU{3}, 20, 4)
end

# Compare two routes for random fusion trees: expand to an array and permute
# its axes, or perform adjacent tree permutations and then expand. SU2 and SU3
# cases check the composed permutation operations against a direct numerical
# reference, including the resulting leg order and coefficients.
@testset "permutation of FTree test" begin
    test_permutation_randinput(SU{2}, 10000, 20, 100; verbose=0)
    test_permutation_randinput(SU{3}, 100000, 100, 20; verbose=0)
end

# Form random linear combinations of canonical CGTs and contract them directly.
# Independently contract their coefficients with the normalized X-symbol and
# reconstruct the result; the two arrays must agree, including zero-result cases.
# Run this comparison for SU3 and SU2, then merge the generated local cache data
# into their global databases as part of the existing test cleanup.
@testset "X-symbol (normalized) test" begin
    test_Xsym(SU{3}, 5000, 3, 20; verbose=0)
    test_Xsym(SU{2}, 500, 8, 100; verbose=0)
    LurCGT.merge_all_to_global(SU{2})
    LurCGT.merge_all_to_global(SU{3})
end
