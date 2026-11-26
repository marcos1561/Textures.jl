@testset "Networks and persistent identities" begin
    @test canonical_links([(3,1),(1,3),(2,1)]) == [(1,2),(1,3)]
    @test canonical_links([3 1 2; 1 3 1]) == [(1,2),(1,3)]
    @test canonical_links(Tuple{Int,Int}[]) == []
    @test_throws ArgumentError canonical_links([(1,1)])
    @test_throws ArgumentError canonical_links([(0,1)])
    @test_throws ArgumentError canonical_links([(1.0,2.0)])
    @test_throws DimensionMismatch canonical_links(zeros(Int,3,2))
    lc = linkchanges([(1,2),(3,2),(2,1)],[(2,3),(1,3)])
    @test lc == (appeared=[(1,3)],disappeared=[(1,2)],conserved=[(2,3)])
    p0 = [SVector(0.,0.),SVector(1.,0.),SVector(0.,1.)]
    p1 = p0[[3,1]]
    match = commondata(p0,p1,["a","b","c"],["c","a"])
    @test match.first == match.second == p0[[1,3]]
    @test match.ids == ["a","c"]
    matrixmatch = commondata(stack(p0),stack(p1),[10,20,30],[30,10])
    @test matrixmatch.first == matrixmatch.second == stack(p0[[1,3]])
    @test linkids([(1,3),(2,1)],[20,10,30]) == [(20,30),(10,20)]
    # Comparing flattened endpoint IDs would incorrectly match (1,3) and (1,2).
    @test isempty(commonlinks([(1,3)],[(1,2)],[1,2,3],[1,2,3]).first)
    matched = commonlinks([(1,3)],[(1,2)],[20,99,10],[10,20])
    @test matched == (first=[(3,1)],second=[(1,2)])
    @test_throws ArgumentError Frame(p0,[(1,2)];ids=[1,1,2])
    @test_throws DimensionMismatch Frame(p0,[(1,2)];ids=[1,2])
    @test_throws BoundsError Frame(p0,[(1,4)])
    @test_throws ArgumentError Frame([SVector(NaN,0.)],Tuple{Int,Int}[])
    @test Frame(p0,[(2,1),(1,2)]).links == [(1,2)]
end
