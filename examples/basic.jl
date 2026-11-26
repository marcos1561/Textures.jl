using Textures, Grids, StaticArrays, Random

rng = MersenneTwister(12)
grid = RegularGrid((6,4);extent=(4.,3.))
points0 = rand(rng,grid,500)
points1 = [SVector(1.01p[1]+0.02p[2],0.99p[2]) for p in points0]
f0 = Frame(points0,voronoilinks(points0))
f1 = Frame(points1,voronoilinks(points1))
result = analyze(grid,f0,f1;dt=0.1)

println("Grid: ",grid)
println("Links at the two times: ",length(f0.links),", ",length(f1.links))
println("Cell [3,2] texture: ",result.M[3,2])
println("Cell [3,2] strain rate: ",result.V[3,2])

s0,s1 = texture_sum(grid,points0,f0.links),texture_sum(grid,points1,f1.links)
@assert (s1.sum.-s0.sum)./0.1 ≈ result.count .* (result.B.+result.T.+result.transport)
