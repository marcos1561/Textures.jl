using Textures, Grids, StaticArrays, GLMakie

include("basic.jl")
figure = Figure(size=(900,400))
axis = Axis(figure[1,1];aspect=DataAspect(),title="Texture")
plotgrid!(axis,grid;color=:gray)
plotlinks!(axis,points0,f0.links;color=(:gray,0.3),linewidth=0.5)
plottexture!(axis,grid,result.M;scale=2,color=:blue)
axis2 = Axis(figure[1,2];aspect=DataAspect(),title="Geometrical strain rate")
plotgrid!(axis2,grid;color=:gray)
plottexture!(axis2,grid,result.V;scale=1,color=:red)

# save(isempty(ARGS) ? joinpath(@__DIR__,"textures.png") : only(ARGS),figure)
figure
