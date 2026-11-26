module TexturesMakieExt

using Textures, Grids, StaticArrays, LinearAlgebra
import Makie

function _linkvertices(points,links)
    Textures._pointdim(points) == 2 || throw(ArgumentError("plotlinks! requires 2D points"))
    Textures._validate_points(points)
    Textures._validate_links(links,Textures._npoints(points))
    vertices = Makie.Point2d[]
    for k in 1:Textures._nlinks(links)
        a,b = Textures._link(links,k)
        for i in (a,b)
            p = Textures._point(points,i,Val(2),Float64)
            push!(vertices,Makie.Point2d(p...))
        end
        push!(vertices,Makie.Point2d(NaN,NaN))
    end
    return vertices
end

_observable(x) = x isa Makie.Observable ? x : Makie.Observable(x)
function Textures.plotlinks!(axis::Makie.Axis,points,links; kwargs...)
    vertices = Makie.lift(_linkvertices,_observable(points),_observable(links))
    return Makie.lines!(axis,vertices; kwargs...)
end

function _ellipses(centers,shape,tensors,scale,resolution)
    size(tensors) == shape || throw(DimensionMismatch("tensor field must have grid shape $shape"))
    ellipses,axes = Makie.Point2d[],Makie.Point2d[]
    for (center,M) in zip(centers,tensors)
        size(M) == (2,2) || throw(DimensionMismatch("ellipse tensors must be 2 × 2"))
        all(isfinite,M) || continue # undefined U is deliberately omitted
        isapprox(M,transpose(M)) || throw(ArgumentError("ellipse tensors must be symmetric"))
        iszero(M) && continue
        E = eigen(Symmetric(M))
        radii = scale*abs.(E.values)
        for theta in range(0,2π;length=resolution+1)
            p = center+E.vectors*SVector(radii[1]*cos(theta),radii[2]*sin(theta))
            push!(ellipses,Makie.Point2d(p...))
        end
        push!(ellipses,Makie.Point2d(NaN,NaN))
        for k in 1:2
            E.values[k] > 0 || continue
            direction = radii[k]*E.vectors[:,k]
            push!(axes,Makie.Point2d((center-direction)...),Makie.Point2d((center+direction)...),Makie.Point2d(NaN,NaN))
        end
    end
    return (ellipses,axes)
end

function Textures.plottexture!(axis::Makie.Axis,g::AbstractGrid,tensors;
                               scale::Real=1,resolution::Integer=64,color=:black,
                               linewidth=1,axis_kwargs=NamedTuple(),kwargs...)
    ndims(g) == 2 || throw(ArgumentError("plottexture! requires a 2D grid"))
    isfinite(scale) && scale > 0 || throw(ArgumentError("scale must be positive and finite"))
    resolution >= 8 || throw(ArgumentError("resolution must be at least 8"))
    centers = cellcenters(g)
    geometry = Makie.lift(_observable(tensors)) do m
        _ellipses(centers,size(g),m,scale,resolution)
    end
    ellipses = Makie.lines!(axis,Makie.lift(first,geometry);color,linewidth,kwargs...)
    axes = Makie.lines!(axis,Makie.lift(last,geometry);color,linewidth,axis_kwargs...)
    return (ellipses=ellipses,axes=axes)
end

function _editor_frame(sites,linker)
    p,ids = sites.points,sites.ids
    # During interactive editing a set may temporarily be collinear. Keep the
    # points visible and the network empty until it spans the plane again.
    links = if length(p) >= 3 && rank(reduce(hcat,[x-p[1] for x in p])) < 2
        Tuple{Int,Int}[]
    else
        linker(p)
    end
    return Frame(p,links;ids)
end

function Textures.playground(;
        points0=[SVector(-0.5,0.),SVector(0.5,0.),SVector(0.,1.),SVector(0.,-1.)],
        points1=copy(points0),
        grid=RegularGrid((1,1);extent=(4.,4.)),dt=1.,quantity::Symbol=:M,
        links=VoronoiLinks(),show_ids::Bool=true,scale::Real=0.5,reference=I)
    ndims(grid) == 2 || throw(ArgumentError("playground requires a 2D grid"))
    Textures._time_step(dt)
    quantities = (:M,:B,:T,:V,:P,:U)
    quantity in quantities || throw(ArgumentError("quantity must be one of $quantities"))
    p0 = [Textures._point(points0,i,Val(2),Float64) for i in 1:Textures._npoints(points0)]
    p1 = [Textures._point(points1,i,Val(2),Float64) for i in 1:Textures._npoints(points1)]
    sites = (Makie.Observable((points=p0,ids=collect(1:length(p0)))),
             Makie.Observable((points=p1,ids=collect(1:length(p1)))))
    frames = map(sites) do s
        Makie.lift(s) do data
            _editor_frame(data,links)
        end
    end
    result = Makie.lift(frames...) do a,b
        analyze(grid,a,b;dt,reference)
    end
    selected = Makie.Observable(quantity)
    figure = Makie.Figure(size=(1000,560))
    Makie.Label(figure[0,1:2],"Left click: add or drag · Right click: remove")
    menu = Makie.Menu(figure[3,1:2];options=[(string(q),q) for q in quantities],default=string(quantity))
    Makie.on(q -> (selected[]=q),menu.selection)
    axes = ntuple(i -> Makie.Axis(figure[1,i];aspect=Makie.DataAspect(),title="Frame $(i-1)"),2)
    next_id = Ref(max(length(p0),length(p1))+1)
    function set_frame!(i,points; ids=collect(1:Textures._npoints(points)))
        i in (1,2) || throw(BoundsError(sites,i))
        Textures._validate_points(points) == 2 || throw(DimensionMismatch("editor points must be 2D"))
        Textures._validate_ids(ids,Textures._npoints(points))
        all(id -> id isa Integer,ids) || throw(ArgumentError("editor IDs must be integers"))
        ps = [Textures._point(points,k,Val(2),Float64) for k in 1:Textures._npoints(points)]
        sites[i][] = (points=ps,ids=collect(Int,ids))
        next_id[] = max(next_id[],maximum(ids;init=0)+1)
        return nothing
    end
    function copy_frame!(source,destination)
        s = sites[source][]
        set_frame!(destination,copy(s.points);ids=copy(s.ids))
    end
    for i in 1:2
        axis = axes[i]
        Grids.plotgrid!(axis,grid;color=:gray)
        scatterpoints = Makie.lift(s -> [Makie.Point2d(p...) for p in s.points],sites[i])
        Makie.scatter!(axis,scatterpoints;color=:red,markersize=12)
        edges = Makie.lift(f -> _linkvertices(f.points,f.links),frames[i])
        Makie.lines!(axis,edges;color=:gray,linewidth=2)
        if show_ids
            labels = Makie.lift(s -> string.(s.ids),sites[i])
            Makie.text!(axis,scatterpoints;text=labels,offset=(8,8),fontsize=12)
        end
        matrices = Makie.lift(result,frames[i],selected) do r,f,q
            q === :M ? texture(grid,f.points,f.links) : getproperty(r,q)
        end
        Textures.plottexture!(axis,grid,matrices;scale,color=:blue)
        button = Makie.Button(figure[2,i];label="Copy other frame")
        Makie.on(_ -> copy_frame!(3-i,i),button.clicks)
        dragged = Ref(0)
        hitradius = grid isa Grids.AbstractRectangularGrid ? 0.035maximum(Grids.extent(grid)) :
                    0.07last(Grids.edges(grid)[1])
        Makie.on(Makie.events(axis.scene).mousebutton;priority=2) do event
            if event.action == Makie.Mouse.release
                wasdragging = dragged[] != 0
                dragged[] = 0
                return Makie.Consume(wasdragging)
            end
            Makie.is_mouseinside(axis.scene) || return Makie.Consume(false)
            point = SVector{2,Float64}(Makie.mouseposition(axis.scene))
            s = sites[i][]
            distances = [norm(p-point) for p in s.points]
            nearest = isempty(distances) ? 0 : argmin(distances)
            hit = nearest != 0 && distances[nearest] < hitradius
            if event.button == Makie.Mouse.left
                if hit
                    dragged[] = nearest
                else
                    set_frame!(i,vcat(s.points,[point]);ids=[s.ids;next_id[]])
                    dragged[] = length(s.points)+1
                end
                return Makie.Consume(true)
            elseif event.button == Makie.Mouse.right && hit
                keep = setdiff(eachindex(s.points),[nearest])
                set_frame!(i,s.points[keep];ids=s.ids[keep])
                return Makie.Consume(true)
            end
            return Makie.Consume(false)
        end
        Makie.on(Makie.events(axis.scene).mouseposition;priority=2) do _
            dragged[] == 0 && return Makie.Consume(false)
            Makie.is_mouseinside(axis.scene) || return Makie.Consume(true)
            s = sites[i][]
            points = copy(s.points)
            points[dragged[]] = SVector{2,Float64}(Makie.mouseposition(axis.scene))
            set_frame!(i,points;ids=s.ids)
            return Makie.Consume(true)
        end
    end
    return (figure=figure,sites=sites,frames=frames,results=result,quantity=selected,
            set_frame! = set_frame!,copy_frame! = copy_frame!)
end

end
