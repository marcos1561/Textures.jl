using Textures, Grids, StaticArrays, Random, Printf

function measure(label,f,n; repeats=5)
    f()
    elapsed = minimum(@elapsed(f()) for _ in 1:repeats)
    bytes = @allocated f()
    @printf("%-25s %9.3f ms  %9.2f M links/s  %10d bytes\n",label,1e3elapsed,n/elapsed/1e6,bytes)
end

function main(n=100_000)
    rng = MersenneTwister(42)
    grid = RegularGrid((40,40);extent=(2.,2.))
    points0 = [SVector{2}(2rand(rng,2).-1) for _ in 1:n+1]
    points1 = points0 .+ [SVector{2}(0.01randn(rng,2)) for _ in eachindex(points0)]
    links = [(i,i+1) for i in 1:n]
    sums = texture_sum(grid,points0,links)
    geo = geometrical_sum(grid,points0,points1,links;dt=0.01)
    println("Julia ",VERSION,"; ",Sys.CPU_NAME,"; ",n," 2D links, 3 samples/link, 40 × 40 grid")
    measure("texture_sum",()->texture_sum(grid,points0,links),n)
    measure("texture_sum!",()->texture_sum!(sums.sum,sums.count,grid,points0,links),n)
    measure("geometry + transport!",()->geometrical_sum!(geo.C,geo.count,grid,points0,points1,links;
                                                      dt=0.01,transport_buffer=geo.transport),n)
    # Triangulation has a separate setup cost from the streaming kernels.
    sites = points0[1:min(n,10_000)]
    measure("voronoilinks (sites/s)",()->voronoilinks(sites),length(sites);repeats=3)
end

main(isempty(ARGS) ? 100_000 : parse(Int,ARGS[1]))
