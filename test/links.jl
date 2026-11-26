@testset "Voronoi adjacency" begin
    @test voronoilinks(SVector{2,Float64}[]) == []
    @test voronoilinks([SVector(0.,0.)]) == []
    @test voronoilinks([SVector(0.,0.),SVector(1.,0.)]) == [(1,2)]
    @test voronoilinks([SVector(0.),SVector(2.),SVector(1.)]) == [(1,3),(2,3)]
    triangle = [SVector(0.,0.),SVector(2.,0.),SVector(0.,1.)]
    @test voronoilinks(triangle) == [(1,2),(1,3),(2,3)]
    @test voronoilinks(stack(triangle)) == voronoilinks(triangle)
    @test voronoilinks(Float32.(stack(triangle))) == voronoilinks(triangle)
    @test VoronoiLinks(max_distance=2)(triangle) == [(1,3)]
    square = [SVector(0.,0.),SVector(1.,0.),SVector(1.,1.),SVector(0.,1.)]
    @test voronoilinks(square) == [(1,2),(1,4),(2,3),(3,4)]
    tetrahedron = [SVector(0.,0.,0.),SVector(1.,0.,0.),SVector(0.,1.,0.),SVector(0.,0.,1.)]
    @test length(voronoilinks(tetrahedron)) == 6
    simplex4 = vcat([zero(SVector{4,Float64})],
                   [SVector{4,Float64}(ntuple(j -> i == j ? 1. : 0.,4)) for i in 1:4])
    @test length(voronoilinks(simplex4)) == 10
    cube = [SVector(Float64(x),Float64(y),Float64(z)) for x in 0:1 for y in 0:1 for z in 0:1]
    expected = [(i,j) for i in 1:8 for j in i+1:8 if norm(cube[j]-cube[i]) == 1]
    @test voronoilinks(cube) == expected
    @test_throws ArgumentError voronoilinks([SVector(0.,0.),SVector(0.,0.)])
    @test_throws ArgumentError voronoilinks([SVector(0.,0.),SVector(1.,0.),SVector(2.,0.)])
    @test_throws ArgumentError voronoilinks(triangle;max_distance=-1)
end
