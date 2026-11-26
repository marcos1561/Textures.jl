using CairoMakie
import Makie

@testset "Optional Makie plotting and playground" begin
    g = RegularGrid((2,1);extent=(4.,2.))
    fig = Figure(size=(600,300))
    ax = Axis(fig[1,1];aspect=DataAspect())
    p = [SVector(-1.,0.),SVector(0.,0.),SVector(0.,1.)]
    @test plotlinks!(ax,p,[(1,2),(2,3)]) isa Makie.Lines
    field = Makie.Observable(reshape([@SMatrix([1. 0.;0. -0.5]),zero(SMatrix{2,2,Float64,4})],2,1))
    plotted = plottexture!(ax,g,field)
    @test plotted.ellipses isa Makie.Lines
    @test plotted.axes isa Makie.Lines
    field[] = fill(zero(SMatrix{2,2,Float64,4}),2,1)
    @test isempty(plotted.ellipses[1][])
    @test_throws ArgumentError plottexture!(ax,g,field;scale=0)
    @test_throws DimensionMismatch plottexture!(ax,g,fill(one(SMatrix{2,2,Float64,4}),2))
    app = playground(;points0=p,grid=g)
    @test app.figure isa Makie.Figure
    @test all(iszero,app.results[].B)
    app.set_frame!(2,vcat(p,[SVector(1.,0.)]);ids=[1,2,3,4])
    @test sum(app.results[].appeared_count) > 0
    app.copy_frame!(2,1)
    @test app.sites[1][] == app.sites[2][]
    @test all(iszero,app.results[].T)
    app.set_frame!(1,[SVector(0.,0.),SVector(0.5,0.),SVector(1.,0.)])
    @test isempty(app.frames[1][].links)
    mktempdir() do dir
        path = joinpath(dir,"textures.png")
        save(path,fig)
        @test filesize(path) > 1000
        save(joinpath(dir,"playground.png"),app.figure)
        @test filesize(joinpath(dir,"playground.png")) > 1000
    end
end
