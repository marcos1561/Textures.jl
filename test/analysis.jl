@testset "Finite-time affine geometry" begin
    g = RegularGrid((1,1);extent=(20.,20.))
    pmid = [SVector(0.,0.),SVector(2.,0.),SVector(1.,1.)]
    L = @SMatrix [0.2 -0.8;0.5 -0.1]
    dt = 0.04
    p0,p1 = [(I-dt/2*L)*p for p in pmid],[(I+dt/2*L)*p for p in pmid]
    links = [(1,2),(1,3),(2,3)]
    geo = @inferred geometrical_sum(g,p0,p1,links;dt)
    Mmid = texture(g,pmid,links)[1]
    C = geo.C[1]/geo.count[1]
    @test velocity_gradient(Mmid,C) ≈ transpose(L)
    s0,s1 = texture_sum(g,p0,links),texture_sum(g,p1,links)
    @test geometrical_rate(geo.C[1]) ≈ (s1.sum[1]-s0.sum[1])/dt
    @test iszero(geo.transport[1])
    buffer,counts,transport = similar(geo.C),similar(geo.count),similar(geo.transport)
    @test geometrical_sum!(buffer,counts,g,p0,p1,links;dt,transport_buffer=transport) == geo
    @test geometrical_sum!(buffer,counts,g,p0,p1,links;dt).transport === nothing
    @test_throws ArgumentError geometrical_sum(g,p0,p1,links;dt=0)
    @test_throws DimensionMismatch geometrical_sum(g,p0,p1,links;dt,links1=links[1:1])
end

@testset "Texture balance including transport and topology" begin
    rng = MersenneTwister(58)
    grids = (RegularGrid((3,4);extent=(2.,2.)),
             RectangularGrid(([-1.,-0.2,0.8,1.],[-1.,0.4,1.])),
             PolarGrid([0.,0.4,0.9,1.4],[0.,π/3,π,2π]))
    for g in grids, n in (1,2,5)
        p0 = [SVector{2}(rand(rng,2).*3 .- 1.5) for _ in 1:16]
        p1 = p0 .+ [SVector{2}(randn(rng,2).*0.5) for _ in 1:16]
        l0 = [(k,k+1) for k in 1:14]
        l1 = [(k,k+1) for k in 3:15]
        dt = 0.07
        f0,f1 = Frame(p0,l0),Frame(p1,l1)
        r = analyze(g,f0,f1;dt,points_per_link=n,reference=I)
        s0,s1 = texture_sum(g,p0,l0;points_per_link=n),texture_sum(g,p1,l1;points_per_link=n)
        extensive = (s1.sum.-s0.sum)./dt
        @test r.count .* (r.B.+r.T.+r.transport) ≈ extensive atol=1e-12
        @test r.count == (s0.count.+s1.count)./2
        @test r.M == cellnormalize((s0.sum.+s1.sum)./2,r.count)
        @test all(issymmetric,r.P)
        ch = changes(g,p0,p1,l0,l1;dt,points_per_link=n)
        @test ch.C ≈ r.C .* r.count
        @test ch.T ≈ r.T .* r.count
    end
    # A rigidly translated link has pure transport, even when it exits the grid.
    g = RegularGrid((2,1);extent=(2.,2.))
    p0,p1 = [SVector(-0.9,0.),SVector(-0.5,0.)],[SVector(1.1,0.),SVector(1.5,0.)]
    geo = geometrical_sum(g,p0,p1,[(1,2)];dt=1,points_per_link=1)
    @test all(c -> norm(c) < 1e-14,geo.C)
    @test sum(geo.transport) ≈ -(@SMatrix [0.16 0.;0. 0.])
end

@testset "Original networks, births, deaths, and series" begin
    g = RegularGrid((1,1);extent=(20.,20.))
    p = [SVector(0.,0.),SVector(1.,0.),SVector(0.,2.)]
    f0 = Frame(p,[(1,2),(2,3),(1,3)];ids=[10,20,30])
    perm = [3,1,2]
    f1 = Frame(p[perm],[(1,2),(1,3),(2,3)];ids=[30,10,20])
    r = analyze(g,f0,f1;dt=0.1)
    @test all(iszero,r.C) && all(iszero,r.T)
    @test r.conserved_count[1] == 9
    birth = Frame(vcat(p,[SVector(1.,1.)]),[(1,2),(1,3),(2,3),(2,4)];ids=[10,20,30,40])
    rb = analyze(g,f0,birth;dt=0.2)
    @test rb.appeared_count[1] == 3
    @test rb.disappeared_count[1] == 0
    @test rb.T[1] ≈ (@SMatrix [0. 0.;0. 1.]) * (3/0.2/rb.count[1])
    @test analyze(g,birth,f0;dt=0.2).T ≈ -rb.T
    @test analyze_series(g,[f0,f0],[f1,birth];dt=0.2).count == (r.count.+rb.count)
    series = analyze_series(g,(f for f in (f0,f0)),(f for f in (f1,birth));dt=[0.2,0.2])
    @test series.T ≈ cellnormalize(rb.T.*rb.count,series.count)
    @test series.M ≈ cellnormalize(r.M.*r.count.+rb.M.*rb.count,series.count)
    @test analyze(g,p,p;dt=1).M == texture(g,p,voronoilinks(p))
    @test_throws DimensionMismatch analyze_series(g,[f0],[f1,birth];dt=1)
    @test_throws DimensionMismatch analyze_series(g,[f0],[f1];dt=Float64[])
    @test_throws DimensionMismatch analyze_series(g,[f0],[f1];dt=[1,1])
    @test_throws ArgumentError analyze_series(g,Frame[],Frame[];dt=1)
    @test_throws ArgumentError analyze(g,f0,f1;dt=NaN)
    empty = Frame(SVector{2,Float64}[],Tuple{Int,Int}[])
    @test all(iszero,analyze(g,empty,empty;dt=1).M)
    p32 = [SVector{2,Float32}(x.*1.271) for x in p]
    p64 = [x.*1.2345678912345 for x in p]
    f32,f64 = Frame(p32,f0.links),Frame(p64,f0.links)
    r32,r64 = analyze(g,f32,f32;dt=1f0),analyze(g,f64,f64;dt=1.)
    mixed = analyze_series(g,[f32,f64],[f32,f64];dt=[1f0,1.])
    @test mixed.M ≈ cellnormalize(r32.M.*r32.count.+r64.M.*r64.count,mixed.count) rtol=1e-14
end

@testset "Texture balance in 1D–4D" begin
    for D in 1:4
        rng = MersenneTwister(D)
        p0 = [SVector{D}(2rand(rng,D).-1) for _ in 1:15]
        p1 = [p+SVector{D}(0.3randn(rng,D)) for p in p0]
        l0,l1 = [(i,i+1) for i in 1:13],[(i,i+1) for i in 2:14]
        g = RegularGrid(ntuple(_ -> 2,D);extent=ntuple(_ -> 2.,D))
        r = analyze(g,Frame(p0,l0),Frame(p1,l1);dt=0.1)
        s0,s1 = texture_sum(g,p0,l0),texture_sum(g,p1,l1)
        @test (s1.sum.-s0.sum)./0.1 ≈ r.count.*(r.B.+r.T.+r.transport)
    end
end
