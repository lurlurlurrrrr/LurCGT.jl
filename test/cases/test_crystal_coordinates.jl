# Check that F4 Dynkin labels and internal integer weight coordinates round-trip,
# including a signed label that is not a highest weight. Each simple-root step
# must use the expected reversed axis, subtract the corresponding Cartan column
# in label coordinates, and decrease the ordering used by crystal traversal.
@testset "F4 integer weight coordinates" begin
    A = LurCGT._exceptional_cartan(F4)
    for q in ((1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(-1,2,-3,4))
        z = LurCGT.qlab2mwz(F4,q)
        @test LurCGT.getqlabel(F4,z) == q
        for i in 1:4
            step = LurCGT.getdz(F4,i)
            # F4 simple-root steps follow the reversed coordinate-axis convention.
            @test step == ntuple(j -> Int(j==5-i),4)
            @test LurCGT.getqlabel(F4,z .- step) == q .- Tuple(A[:,i])
            @test LurCGT.rev_less(z .- step,z)
        end
    end
end

# Protect the integer scaling conventions for E6 and E7: their simple-root steps
# use scales three and two, respectively. Round trips and lowering steps must
# agree with the Cartan matrix. Metric checks distinguish physical root inner
# products from coordinate-axis dot products, especially for adjacent nodes.
@testset "exceptional scaled-root coordinates" begin
    for S in (E6,E7)
        r = nzops(S); d = S == E6 ? 3 : 2
        A = LurCGT._exceptional_cartan(S)
        metric_numerator = reverse(reverse(A; dims=1); dims=2)
        steps = LurCGT.getdzs(S)
        labels = [LurCGT._unit_label(S,k) for k in 1:r]
        push!(labels,ntuple(i -> i,r))
        for q in labels
            z = LurCGT.qlab2mwz(S,q)
            @test LurCGT.getqlabel(S,z) == q
            for i in 1:r
                lowered = z .- Tuple(steps[i])
                @test LurCGT.getqlabel(S,lowered) == q .- Tuple(A[:,i])
                @test LurCGT.rev_less(lowered,z)
            end
        end
        for i in 1:r
            @test steps[i] == [j == r+1-i ? d : 0 for j in 1:r]
            @test LurCGT.qlab2mwz(S,Tuple(A[:,i])) == Tuple(steps[i])
            for j in 1:r
                @test dot(steps[i],metric_numerator*steps[j]) == d^2*A[i,j]
            end
        end
        # Coordinate-unit steps for adjacent nodes are not physically orthogonal.
        @test dot(steps[1],metric_numerator*steps[3]) == -d^2
    end
end

# Check that each selected minuscule fundamental has the expected label and
# number of crystal vertices. Its highest vertex and all descendants must use
# single integer symbols whose weights occur in the numerical representation.
# Symbols are checked across the selected nodes of each symmetry so that two
# fundamental seeds cannot accidentally share a vertex identifier.
@testset "minuscule seeds and integer crystal words" begin
    for (S,nodes,dims) in ((SU{3},[1,2],[3,3]),(Sp{6},[1],[6]),
                           (SO{4},[1,2],[2,2]),(SO{6},[1,2,3],[6,4,4]),
                           (SO{8},[1,3,4],[8,8,8]),(E6,[1,6],[27,27]),(E7,[7],[56]))
        symbols = Set{Int}()
        for (k,d) in zip(nodes,dims)
            q = LurCGT._unit_label(S,k)
            rep = LurCGT.get_minuscule_irep(S,BigInt,k)
            @test rep.qlabel == q
            @test dimension(rep) == d
            highest = LurCGT.mw_crystal_qlabel(S,q)
            @test length(highest.word) == 1
            vertices = LurCGT._component_vertices(S,highest)
            @test length(vertices) == d
            for v in vertices
                @test length(v.word) == 1
                # Symbols must be unique across the tested fundamental seeds of one symmetry.
                @test !(only(v.word) in symbols)
                push!(symbols,only(v.word))
                @test haskey(rep.Sz,LurCGT.get_weight(v))
            end
        end
    end
end


@testset "weight-basis Gram matrix equivalence" begin
    # Unequal factor dimensions and multiple blocks expose leg-order mistakes.
    for RT in (Int, Int128, BigInt)
        z = (0,)
        metrics1 = Dict((1,) => RT[2 1; 1 3], (0,) => reshape(RT[3], 1, 1))
        metrics2 = Dict((-1,) => RT[4 1 0; 1 3 1; 0 1 2], (0,) => RT[2 1; 1 2])
        info = Dict(z => LurCGT.WeightInfo{1}(
            ((1,), (-1,)) => (1, 6), ((0,), (0,)) => (7, 8)))
        basis = RT[1 0 -1; 0 2 0; 3 0 1; 0 -1 2; 1 1 0; 2 0 1; 0 3 1; 1 -2 0]
        before = copy(basis)
        for n in (0, 1, 3)
            actual = LurCGT.get_innerprodmat(SU{2}, RT, z, basis, n, metrics1, metrics2, info)
            reference = LurCGT.get_innerprodmat_old(SU{2}, RT, z, basis, n, metrics1, metrics2, info)
            @test actual == reference
            @test actual isa Matrix{RT}
        end
        @test basis == before
    end
end
