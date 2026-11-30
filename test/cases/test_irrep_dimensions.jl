sp6_dim = Dict(
    (0,0,0) => 1, (1,0,0) => 6, (0,0,1) => 14, (0,1,0) => 14,
    (2,0,0) => 21, (3,0,0) => 56, (1,1,0) => 64, (1,0,1) => 70,
    (0,0,2) => 84, (0,2,0) => 90, (0,1,1) => 126, (4,0,0) => 126,
    (2,1,0) => 189, (2,0,1) => 216, (0,0,3) => 330, (1,2,0) => 350,
    (1,0,2) => 378, (0,3,0) => 385, (3,1,0) => 448, (1,1,1) => 512,
    (3,0,1) => 525, (0,1,2) => 594, (0,2,1) => 616, (2,2,0) => 924,
    (2,0,2) => 1078, (1,3,0) => 1344, (2,1,1) => 1386, (1,2,1) => 2205,
    (1,1,2) => 2240
)

# Construct the Sp6 representations in the fixed reference table and compare
# the resulting dimensions. The cases span trivial and fundamental labels,
# repeated labels, and mixed labels up to dimension 2240, catching construction
# errors that would not appear when testing only small fundamentals.
@testset "Sp(6) irrep dimensionality tests" begin
    for (qlabel, dim) in sp6_dim
        rep = LurCGT.getNsave_irep(Sp{6}, Int, qlabel)
        computed_dim = LurCGT.dimension(rep)
        @test computed_dim == dim
    end
end

# Reference dimensions are from LieART's published irrep tables (Feger et al.,
# Comput. Phys. Commun. 2016, https://doi.org/10.1016/j.cpc.2015.10.011).
# Compare constructed representations with the published reference dimensions
# cited above across SU, SO, Sp, G2, F4, E6, and E7. Fundamental and selected
# higher-weight cases exercise distinct construction paths. Keeping fixed
# external values avoids comparing two results from the same implementation.
@testset "irrep dimensions across symmetry families" begin
    cases = (
        (SU{4}, ((1,0,0)=>4, (0,1,0)=>6, (0,0,1)=>4,
                 (2,0,0)=>10, (1,1,0)=>20, (0,0,2)=>10)),
        (SO{5}, ((1,0)=>5, (0,1)=>4, (2,0)=>14, (0,2)=>10)),
        (Sp{4}, ((1,0)=>4, (0,1)=>5, (2,0)=>10, (1,1)=>16, (0,2)=>14)),
        (G2, ((1,0)=>7, (0,1)=>14, (2,0)=>27, (1,1)=>64)),
        (F4, ((0,0,0,1)=>26, (1,0,0,0)=>52,
              (0,0,1,0)=>273, (0,1,0,0)=>1274)),
        (E6, ((1,0,0,0,0,0)=>27, (0,1,0,0,0,0)=>78)),
        (E7, ((1,0,0,0,0,0,0)=>133, (0,0,0,0,0,0,1)=>56)),
    )
    for (S, reference_dims) in cases
        # Report each symmetry separately while checking all of its reference labels.
        @testset "$S" begin
            for (qlabel, expected_dim) in reference_dims
                rep = LurCGT.getNsave_irep(S, Int128, qlabel)
                @test LurCGT.dimension(rep) == expected_dim
            end
        end
    end
end

