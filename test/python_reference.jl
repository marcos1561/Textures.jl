using TOML

@testset "Original Python numerical fixtures" begin
    ref = TOML.parsefile(joinpath(@__DIR__,"fixtures","python_reference.toml"))
    p0,p1 = [SVector{2}(p) for p in ref["points0"]],[SVector{2}(p) for p in ref["points1"]]
    l0,l1 = [Tuple(Int.(l).+1) for l in ref["links0"]],[Tuple(Int.(l).+1) for l in ref["links1"]]
    g = RegularGrid((3,2);extent=(2.,2.))
    M = texture_sum(g,p0,l0)
    T = topological_sum(g,p0,p1,l0,l1;dt=0.1)
    for I in CartesianIndices(g)
        i,j = Tuple(I)
        @test pack_symmetric(M.sum[I]) ≈ ref["M"][i][j]
        @test M.count[I] == ref["count"][i][j]
        @test pack_symmetric(T.T[I]) ≈ ref["T"][i][j]
        @test T.appeared_count[I] == ref["appeared_count"][i][j]
        @test T.disappeared_count[I] == ref["disappeared_count"][i][j]
    end
    common = linkchanges(l0,l1).conserved
    geo = geometrical_sum(RegularGrid((1,1);extent=(2.,2.)),p0,p1,common;dt=0.1)
    originalC = reduce(vcat,transpose.(ref["C_original"][1][1]))
    # Deliberate correction: Eq. C.7 and the affine derivation require l * dl'.
    @test geo.C[1] ≈ transpose(originalC)
    @test geo.count[1] == ref["conserved_count"][1][1]
    @test voronoilinks(p0) == l0
    p3 = [SVector{3}(p) for p in ref["points3"]]
    @test voronoilinks(p3) == [Tuple(Int.(l).+1) for l in ref["delaunay_links3"]]
    @test issubset([Tuple(Int.(l).+1) for l in ref["links3"]],voronoilinks(p3))
    for (edge,witness) in zip(ref["omitted_ridges3"],ref["witnesses3"])
        a,b = edge.+1
        w = SVector{3}(witness)
        dist = sum(abs2,w-p3[a])
        @test dist ≈ sum(abs2,w-p3[b])
        @test all(i -> i in (a,b) || sum(abs2,w-p3[i]) > dist+0.1,eachindex(p3))
    end
end
