# Check that mixed highest-weight labels expand into integer tensor words with
# the correct total weight across classical groups. Explicit G2 and SO7 words
# protect the ordering and repetition of fundamental symbols, including unit-spin
# factors, rather than checking only the resulting weight.
@testset "highest tensor words" begin
    for (S, q) in ((SU{3}, (2,2)), (Sp{6}, (1,1,1)),
                    (SO{8}, (1,1,2,0)), (SO{8}, (1,1,0,2)),
                    (SO{8}, (0,0,1,1)), (SO{3}, (1,)), (SO{7}, (0,0,1)))
        word = LurCGT.mw_crystal_qlabel(S,q)
        @test word.word isa Vector{Int}
        @test LurCGT.get_weight(word) == LurCGT.qlab2mwz(S,q)
    end
    @test LurCGT.mw_crystal_qlabel(G2, (2, 1)).word == [1, 1, 2, 1]
    @test LurCGT.mw_crystal_qlabel(SO{7}, (1, 1, 2)).word == [1, 2, 1, 4, 4]
end

# Keep the two inequivalent SO8 half-spin labels distinct through conversion to
# internal weight coordinates and back. A swapped final-node convention or a
# loss of spin-label information would break this round trip.
@testset "SO half-spin labels round trip" begin
    for q in ((0, 0, 1, 0), (0, 0, 0, 1))
        @test LurCGT.getqlabel(SO{8}, LurCGT.qlab2mwz(SO{8}, q)) == q
    end
end

# Enumerate every pair of elementary crystal symbols for the selected symmetries
# and compare string lengths and operator actions with the two-factor signature
# rule. Raising and lowering use different tie-breaking inequalities, so equality
# cases are important. Missing local transitions must return nothing, and the
# nonmutating operators must leave the original two-symbol word intact.
@testset "chapter 2 tensor product rule" begin
    for S in (SU{3}, SO{5}, Sp{4}, SO{8}, G2)
        cops = LurCGT.get_crystal_ops(S)
        # All two-factor states, including zero symbols and local strings of length two.
        for x in LurCGT.charlist(S), y in LurCGT.charlist(S), i in 1:LurCGT.nlops(S)
            vertex = LurCGT.CrystalVertex{S}([x, y])
            ex, ey = get(cops.ϵ, (i, x), 0), get(cops.ϵ, (i, y), 0)
            px, py = get(cops.ϕ, (i, x), 0), get(cops.ϕ, (i, y), 0)
            @test LurCGT.epsilon(vertex, cops, i) == ey + max(0, ex - py)
            @test LurCGT.phi(vertex, cops, i) == px + max(0, py - ex)
            for (op, local_ops, index) in (
                (LurCGT.apply_lowering, cops.f[i], py <= ex ? 1 : 2),
                (LurCGT.apply_raising, cops.e[i], py < ex ? 1 : 2),
            )
                result = op(vertex, cops, i)
                if haskey(local_ops, vertex.word[index])
                    expected = copy(vertex.word)
                    expected[index] = local_ops[expected[index]]
                    @test result.word == expected
                else
                    @test result === nothing
                end
            end
            @test vertex.word == [x, y]
        end
    end
end

# Check the length and root-index range of the longest lowering words against
# known positive-root counts. For the classical cases, independently apply the
# listed reflections to explicit Euclidean simple roots and require negative
# results. G2 is covered by the length/index checks but not that Euclidean check.
@testset "longest Weyl words" begin
    for (S, r, count_roots) in ((SU{5}, 4, 10), (Sp{8}, 4, 16),
                               (SO{9}, 4, 16), (SO{8}, 4, 12),
                               (SO{6}, 3, 6), (SO{4}, 2, 2), (G2, 2, 6))
        word = LurCGT.crystal_lowering_word(S)
        @test length(word) == count_roots
        @test all(i -> 1 <= i <= r, word)
        # Reflect simple roots in their Euclidean realization; w0 makes them negative.
        if S != G2
            n = S == SU{5} ? r + 1 : r
            roots = [zeros(Int, n) for _ in 1:r]
            for i in 1:r-1
                roots[i][i] = 1
                roots[i][i+1] = -1
            end
            roots[r][r] = 1
            if S == SU{5}
                roots[r][r+1] = -1
            elseif S in (SO{4}, SO{6}, SO{8})
                roots[r][r-1] = 1
            elseif S == Sp{8}
                roots[r][r] = 2
            end
            for root in roots
                v = copy(root)
                for i in word
                    a = roots[i]
                    v -= div(2dot(v, a), dot(a, a)) * a
                end
                @test first(filter(!iszero, v)) < 0
            end
        end
    end
end

# Traverse complete components from their highest vertices and verify that each
# root string has exactly the length reported by epsilon and phi. Raising must
# undo lowering, with the expected weight and string-length changes. Mutating
# operations must match their nonmutating counterparts without corrupting stored
# vertices or dictionary keys. Compare graph traversal with longest-word traversal,
# check known dimensions, and retain distinct vertices at repeated weights.
@testset "crystal component strings and published words" begin
    for (S, q, dim) in (
        (SU{3}, (1, 1), 8), (SU{3}, (2, 1), 15),
        (SO{5}, (1, 2), 35), (Sp{4}, (1, 1), 16),
        (SO{8}, (0, 1, 0, 0), 28), (SO{8}, (0, 0, 1, 1), 56),
        (SO{8}, (0, 0, 2, 0), 35), (SO{8}, (0, 0, 0, 2), 35),
        (G2, (0, 1), 14), (G2, (1, 1), 64),
    )
        cops = LurCGT.get_crystal_ops(S)
        highest = LurCGT.mw_crystal_qlabel(S, q)
        @test LurCGT.getqlabel(S, LurCGT.get_weight(highest)) == q
        @test all(i -> LurCGT.epsilon(highest, cops, i) == 0, 1:LurCGT.nlops(S))
        seen = Dict(highest => 1)
        vertices = [highest]
        for vertex in vertices
            saved_word, saved_hash = copy(vertex.word), hash(vertex)
            for i in 1:LurCGT.nlops(S)
                eps, ph = LurCGT.epsilon(vertex, cops, i), LurCGT.phi(vertex, cops, i)
                for (op, count) in ((LurCGT.apply_raising, eps), (LurCGT.apply_lowering, ph))
                    current = vertex
                    for _ in 1:count
                        current = op(current, cops, i)
                        @test current !== nothing
                    end
                    @test op(current, cops, i) === nothing
                end
                lowered = LurCGT.apply_lowering(vertex, cops, i)
                if lowered !== nothing
                    @test LurCGT.apply_raising(lowered, cops, i) == vertex
                    @test LurCGT.get_weight(lowered) == LurCGT.get_weight(vertex) .- LurCGT.getdz(S, i)
                    @test LurCGT.epsilon(lowered, cops, i) == eps + 1
                    @test LurCGT.phi(lowered, cops, i) == ph - 1
                    if !haskey(seen, lowered)
                        seen[lowered] = length(vertices) + 1
                        push!(vertices, lowered)
                    end
                end
                scratch = LurCGT.CrystalVertex{S}(copy(vertex.word))
                @test LurCGT.apply_lowering!(scratch, cops, i) == (lowered !== nothing)
                @test scratch == (lowered === nothing ? vertex : lowered)
                raised = LurCGT.apply_raising(vertex, cops, i)
                scratch = LurCGT.CrystalVertex{S}(copy(vertex.word))
                @test LurCGT.apply_raising!(scratch, cops, i) == (raised !== nothing)
                @test scratch == (raised === nothing ? vertex : raised)
            end
            @test vertex.word == saved_word
            # Stable vertex hashes are required while vertices serve as dictionary keys.
            @test hash(vertex) == saved_hash
            @test seen[LurCGT.CrystalVertex{S}(copy(vertex.word))] == seen[vertex]
        end
        @test length(vertices) == dim
        staged = [highest]
        staged_seen = Set(staged)
        for i in LurCGT.crystal_lowering_word(S)
            nsource = length(staged)
            for k in 1:nsource
                current = staged[k]
                while true
                    current = LurCGT.apply_lowering(current, cops, i)
                    current === nothing && break
                    current in staged_seen && break
                    push!(staged_seen, current)
                    push!(staged, current)
                end
            end
        end
        # Traversal by the longest lowering word reaches the same component as graph search.
        @test staged_seen == Set(vertices)
        if S == SU{3} && q == (1, 1)
            @test count(v -> LurCGT.get_weight(v) == (0, 0), vertices) == 2
        end
    end
end

# Exercise numerical irrep construction for mixed labels in SU3, Sp4, and SO8,
# beyond the individual fundamental seeds. Check the requested highest label
# and known total dimension, then sum the metric-block dimensions to ensure the
# weight-space storage accounts for the complete representation.
@testset "mixed highest-weight numerical construction" begin
    for (S, q, dim) in ((SU{3}, (2, 1), 15),
                       (Sp{4}, (1, 1), 16), (SO{8}, (1, 1, 0, 0), 160))
        rep = LurCGT.getNsave_irep(S, BigInt, q)
        @test LurCGT.dimension(rep) == dim
        @test rep.qlabel == q
        @test sum(size(g, 1) for g in values(rep.innerprod)) == dim
    end
end

