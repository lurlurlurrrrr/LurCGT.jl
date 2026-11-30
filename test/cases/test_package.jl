function imported_packages(src_root)
    imported = Set{String}()
    for path in readdir(src_root; join=true)
        if isdir(path)
            union!(imported, imported_packages(path))
            continue
        end
        endswith(path, ".jl") || continue
        for line in eachline(path)
            match(r"^\s*(using|import)\s+([A-Za-z0-9_]+)", line) === nothing && continue
            pkg = match(r"^\s*(using|import)\s+([A-Za-z0-9_]+)", line).captures[2]
            startswith(pkg, ".") && continue
            push!(imported, pkg)
        end
    end
    return imported
end

@testset "package smoke" begin
    @test isabelian(U1)
    exact_cgt = LurCGT.getNsave_cg3(SU{2}, BigInt, ((1,), (1,)), [(0,)])[(0,)]
    cgt, qlabels, directions = to_float(exact_cgt, Float64)
    default_cgt, _, _ = to_float(exact_cgt)
    # Conversion retains the three irrep axes and the outer-multiplicity axis.
    @test size(cgt) == (2, 2, 1, 1)
    @test eltype(default_cgt) == Float64
    @test qlabels == ((1,), (1,), (0,))
    @test directions == ('+', '+', '-')
    @test LurCGT.validout_cache_key(SU{2}, ((1,), (0,))) == LurCGT.validout_cache_key(SU{2}, ((0,), (1,)))
    cache_hit_key = (:cache_hit_no_string_key,)
    cache_hit_obj = (size_byte=1, value=:hit)
    lock(LurCGT.IREP_CACHE_LOCK) do
        LurCGT.IREP_CACHE[(LurCGT.CRYSTAL_BASIS_VERSION, cache_hit_key)] = cache_hit_obj
    end
    # An in-memory hit returns the cached object without constructing a SQLite key.
    @test LurCGT._cached_load(
        () -> error("SQLite string key should not be generated on cache hit"),
        SU{2}, "irreps", cache_hit_key, LurCGT.IREP_CACHE, LurCGT.IREP_CACHE_LOCK) === cache_hit_obj
    conjperm = getNsave_Conjperm(SU{2}, ((1,), (1,)))
    @test conjperm isa LurCGT.Conjperm
    @test conjperm === getNsave_Conjperm(SU{2}, ((1,), (1,)))
    @test conjperm.perm == get_conj_perm(get_CGTom(SU{2}, ((1,), (1,)), ((1,), (1,))))
end

