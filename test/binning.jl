function reference_texture(g,p,links,n)
    D = ndims(g)
    result = [zeros(D,D) for _ in CartesianIndices(g)]
    count = zeros(Int,size(g))
    for (a,b) in links
        ell = p[b]-p[a]
        samples = n == 1 ? [0.5] : collect(range(0,1;length=n))
        for t in samples
            I = cellindex(g,(1-t)*p[a]+t*p[b])
            if isinside(g,I)
                result[I] += [ell[i]*ell[j] for i in 1:D,j in 1:D]
                count[I] += 1
            end
        end
    end
    return result,count
end

@testset "Binning and Grids conventions" begin
    rng = MersenneTwister(278)
    for D in 1:4, n in (1,2,3,7)
        g = RegularGrid(ntuple(_ -> 3,D);extent=ntuple(_ -> 2.,D))
        p = [SVector{D}(rand(rng,D).*3 .- 1.5) for _ in 1:15]
        links = [(k,k+1) for k in 1:14]
        expected,count = reference_texture(g,p,links,n)
        actual = @inferred texture_sum(g,p,links;points_per_link=n)
        @test size(actual.sum) == size(actual.count) == size(g)
        @test actual.sum ≈ expected
        @test actual.count == count == linkcount(g,p,links;points_per_link=n)
        @test texture_sum(g,stack(p),stack(SVector.(links));points_per_link=n) == actual
        @test texture(g,p,links;points_per_link=n) == cellnormalize(actual.sum,actual.count)
        buff = similar(actual.sum); cbuff = similar(actual.count)
        @test texture_sum!(buff,cbuff,g,p,links;points_per_link=n) == actual
        texture_sum!(buff,cbuff,g,p,links;points_per_link=n,accumulate=true)
        @test buff ≈ 2actual.sum
        @test cbuff == 2actual.count
    end
    g = RectangularGrid(([-2.,0.,1.],[-1.,0.,3.]))
    p = [SVector(-2.,0.),SVector(0.,0.),SVector(1.,0.)]
    r = texture_sum(g,p,[(1,2),(2,3)];points_per_link=2)
    @test r.count == [0 1;0 2] # geometric x,y order; upper edge is exterior
    @test r.sum[1,2] == @SMatrix [4. 0.;0. 0.]
    polar = PolarGrid([0.,1.,2.],[0.,π,2π])
    @test sum(linkcount(polar,[SVector(0.1,0.1),SVector(0.4,0.1)],[(1,2)])) == 3
    # Views preserve their physical order without assuming contiguous storage.
    coords = [0. 9. 0.5 9. 0.8;0. 9. 0.5 9. 0.2]
    pv = @view coords[:,1:2:5]
    links = [(1,2),(2,3)]
    @test texture_sum(g,pv,links) == texture_sum(g,copy(pv),links)
    bigsum = fill(zero(SMatrix{2,2,Float64,4}),4,4)
    bigcount = zeros(Int,4,4)
    sv,cv = @view(bigsum[1:2:4,1:2:4]),@view(bigcount[1:2:4,1:2:4])
    @test texture_sum!(sv,cv,g,pv,links) == texture_sum(g,pv,links)
    @test eltype(texture_sum(g,Float32.(copy(pv)),links).sum) == SMatrix{2,2,Float32,4}
    @test_throws ArgumentError texture_sum(g,p,links;points_per_link=0)
    @test_throws ArgumentError texture_sum(g,p,links;points_per_link=1.5)
    @test_throws DimensionMismatch texture_sum(g,[SVector(0.,0.,0.)],Tuple{Int,Int}[])
    @test_throws DimensionMismatch texture_sum!(bigsum,bigcount,g,p,links)
    @test_throws ArgumentError cellnormalize([1.],[0])
    @test_throws ArgumentError cellnormalize([0.],[-1])
    @test cellnormalize([0.],[0]) == [0.]
    @test texture_sum(g,SVector{2,Float64}[],Tuple{Int,Int}[]).count == zeros(Int,size(g))
end
