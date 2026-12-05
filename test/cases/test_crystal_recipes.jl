# Validate recipe catalogues and reject invalid copy indices, label ranks,
# negative highest-weight labels, and an incorrect adjoint target. A cold SO8
# request then exercises recursive construction with isolated databases and an
# empty memory cache: it must construct the requested adjoint and its vector
# factor without eagerly constructing unrelated spinors.
@testset "fundamental recipe metadata and recursive requests" begin
    for S in (SU{3},Sp{6},SO{4},SO{6},SO{8},E6,E7)
        recipes = LurCGT.fundamental_recipes(S)
        @test recipes isa Vector{LurCGT.FundamentalRecipe}
        @test LurCGT.validate_recipe_catalogue(S,recipes) === nothing
        @test LurCGT.irrep_validation_rules(S) isa Vector{LurCGT.IrrepValidationRule}
    end
    bad = LurCGT.fundamental_recipes(SO{8})
    bad[2] = LurCGT.ProductRecipe([0,1,0,0],([1,0,0,0],[1,0,0,0]),0,28)
    @test_throws ArgumentError LurCGT.validate_recipe_catalogue(SO{8},bad)
    bad[2] = LurCGT.ProductRecipe([0,1,0,0],([1,0,0],[1,0,0,0]),1,28)
    @test_throws ArgumentError LurCGT.validate_recipe_catalogue(SO{8},bad)
    bad[2] = LurCGT.ProductRecipe([0,1,0,0],([-1,0,0,0],[1,0,0,0]),1,28)
    @test_throws ArgumentError LurCGT.validate_recipe_catalogue(SO{8},bad)
    @test_throws ArgumentError LurCGT.construct_recipe(SU{3},BigInt,LurCGT.AdjointRecipe([1,0],3))
    mktempdir() do tmp
        withenv("LURCGT_LOCALDB_DIR"=>joinpath(tmp,"local"),
                "LURCGT_GLOBALDB_DIR"=>joinpath(tmp,"global")) do
            LurCGT.close_all_sqlite_dbs()
            lock(LurCGT.IREP_CACHE_LOCK) do
                empty!(LurCGT.IREP_CACHE)
            end
            try
                @test isnothing(LurCGT.load_irep_sqlite(SO{8},BigInt,(2,0,0,0)))
                @test dimension(LurCGT.getNsave_irep(SO{8},BigInt,(0,1,0,0))) == 28
                vector_rep = LurCGT.load_irep_sqlite(SO{8},BigInt,(1,0,0,0))
                @test dimension(vector_rep) == 8
                # The preceding 35-dimensional component is complete, normalized, and reusable.
                incidental = LurCGT.load_irep_sqlite(SO{8},BigInt,(2,0,0,0))
                @test incidental !== nothing
                @test dimension(incidental) == 35
                Sl,Sz,_,wi = LurCGT.tensor_prod_reps(vector_rep,vector_rep)
                mw = LurCGT.qlab2mwz(SO{8},(2,0,0,0))
                canonical = LurCGT.get_irep_frommw(SO{8},Sl,Sz,
                    vector_rep.innerprod,vector_rep.innerprod,mw,wi)
                @test LurCGT.same_irep_fields(incidental,canonical)
                @test only(incidental.innerprod[mw]) == 1
                @test LurCGT.getNsave_irep(SO{8},BigInt,(2,0,0,0)) === incidental
                # Repeated extraction preserves the existing cache object.
                LurCGT.get_irep_frommw(SO{8},Sl,Sz,vector_rep.innerprod,
                    vector_rep.innerprod,LurCGT.qlab2mwz(SO{8},(0,1,0,0)),wi)
                @test LurCGT.load_irep_sqlite(SO{8},BigInt,(2,0,0,0)) === incidental
                lock(LurCGT.IREP_CACHE_LOCK) do
                    empty!(LurCGT.IREP_CACHE)
                end
                @test LurCGT.same_irep_fields(incidental,
                    LurCGT.load_irep_sqlite(SO{8},BigInt,(2,0,0,0)))
                # Unrelated spinors must not be constructed as a side effect.
                @test isnothing(LurCGT.load_irep_sqlite(SO{8},BigInt,(0,0,1,0)))
                @test isnothing(LurCGT.load_irep_sqlite(SO{8},BigInt,(0,0,0,1)))
            finally
                LurCGT.close_all_sqlite_dbs()
                lock(LurCGT.IREP_CACHE_LOCK) do
                    empty!(LurCGT.IREP_CACHE)
                end
            end
        end
    end
end

# Check product construction after fundamental representations have been
# initialized, including larger exceptional representations. The SU3 adjoint
# occurs twice in its tensor square; both copies must canonicalize to identical
# exact representation fields. Also reject absent weights and copy indices,
# protect exact division and primitive inverse metrics, and verify that disk
# reload retains the canonical representation after memory-cache eviction.
@testset "canonical nonfundamental copies after fundamental bootstrap" begin
    for S in (Sp{4},Sp{6},SO{8})
        @test LurCGT.validate_fundamental_ireps(S) > 0
    end
    @test dimension(LurCGT.getNsave_irep(E6,BigInt,(0,1,0,0,0,0))) == 78
    @test dimension(LurCGT.getNsave_irep(E7,BigInt,(1,0,0,0,0,0,0))) == 133
    rules = LurCGT.irrep_validation_rules(SO{8})
    @test LurCGT.validate_fundamental_products(SO{8}; rules) == length(rules)
    rep = LurCGT.getNsave_irep(SU{3},BigInt,(1,1))
    Sl,Sz,_,wi = LurCGT.tensor_prod_reps(rep,rep)
    mw = LurCGT.qlab2mwz(SU{3},(1,1))
    repeated = LurCGT.IrrepValidationRule([1,1],([1,1],[1,1]))
    @test LurCGT.validate_fundamental_products(SU{3};rules=[repeated]) == 2
    absent = LurCGT.IrrepValidationRule([1,0],([1,0],[1,0]))
    @test_throws ArgumentError LurCGT.validate_fundamental_products(SU{3};rules=[absent])
    for copy_index in 1:2
        other = LurCGT.get_irep_frommw(SU{3},Sl,Sz,rep.innerprod,rep.innerprod,mw,wi;copy_index)
        # Each repeated product copy canonicalizes to the same exact representation.
        @test LurCGT.same_irep_fields(rep,other)
    end
    @test_throws ArgumentError LurCGT.get_irep_frommw(SU{3},Sl,Sz,rep.innerprod,rep.innerprod,mw,wi;copy_index=3)
    @test_throws ArgumentError LurCGT.get_irep_frommw(SU{3},Sl,Sz,rep.innerprod,rep.innerprod,(100,100),wi)
    @test_throws ErrorException LurCGT._exact_divide(BigInt(1),2)
    # Inverse-metric numerator matrices remain primitive after canonicalization.
    @test all(gcd(B)==1 for (B,_) in values(rep.inv_innerprod))
    lock(LurCGT.IREP_CACHE_LOCK) do
        delete!(LurCGT.IREP_CACHE,(LurCGT.CRYSTAL_BASIS_VERSION,
            LurCGT.irep_cache_key(SU{3},BigInt,(1,1))))
    end
    @test LurCGT.same_irep_fields(rep,LurCGT.load_irep_sqlite(SU{3},BigInt,(1,1)))
end

