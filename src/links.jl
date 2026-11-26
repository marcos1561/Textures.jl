"""
    VoronoiLinks(; max_distance=Inf)

Callable link generator: `VoronoiLinks()(points)` calls `voronoilinks(points)`.
The optional distance cutoff is strict, as in the Python implementation.
"""
struct VoronoiLinks{T<:Real}
    max_distance::T
    function VoronoiLinks(; max_distance::Real=Inf)
        max_distance > 0 || throw(ArgumentError("max_distance must be positive"))
        new{typeof(max_distance)}(max_distance)
    end
end
(cfg::VoronoiLinks)(points) = voronoilinks(points; max_distance=cfg.max_distance)

"""
    voronoilinks(points; max_distance=Inf)

Return sorted undirected pairs of sites whose Voronoi cells share a facet.
Uses Qhull's Delaunay triangulation in arbitrary dimension, removing artificial
edges across co-spherical cells (e.g. a square's diagonal). Empty and singleton
inputs have no links; two sites have one. Other inputs must span their ambient
space and have distinct, finite coordinates. In 1D, consecutive sites are linked.
"""
function voronoilinks(points; max_distance::Real=Inf)
    D = _validate_points(points)
    max_distance > 0 || throw(ArgumentError("max_distance must be positive"))
    n = _npoints(points)
    p = [_point(points,i,Val(D),Float64) for i in 1:n]
    allunique(p) || throw(ArgumentError("Voronoi sites must have distinct coordinates"))
    n < 2 && return Tuple{Int,Int}[]
    if D == 1
        order = sortperm(p; by=first)
        result = [minmax(order[k],order[k+1]) for k in 1:n-1]
    elseif n == 2
        result = [(1,2)]
    else
        n >= D+1 || throw(ArgumentError("need at least D+1 sites to span D dimensions"))
        # Centering and rescaling improve Qhull and circumcenter conditioning.
        origin = p[1]
        scale = maximum(x -> norm(x-origin), p)
        q = [(x-origin)/scale for x in p]
        coords = reduce(hcat,q)
        rank(coords) == D || throw(ArgumentError("Voronoi sites must span their ambient space"))
        flags = D <= 3 ? "qhull d Qt Qbb Qc Qz" : "qhull d Qt Qbb Qc Qx Qz"
        simplices = MiniQhull.delaunay(coords,flags)
        result = _voronoi_edges(coords, simplices, Val(D))
    end
    filter!(e -> norm(p[e[2]]-p[e[1]]) < max_distance, result)
    return sort!(result)
end

# A primal edge is a Voronoi adjacency exactly when its dual has dimension D-1.
# Dual vertices are simplex circumcenters; boundary facets supply unbounded rays.
function _voronoi_edges(p, simplices, ::Val{D}) where D
    centers = Vector{SVector{D,Float64}}(undef, size(simplices,2))
    edges = Set{Tuple{Int,Int}}()
    candidates = Set{Tuple{Int,Int}}()
    facets = Dict{NTuple{D,Int},Tuple{Int,Int}}()
    for s in axes(simplices,2)
        vertices = sort(SVector{D+1,Int}(ntuple(k -> simplices[k,s],Val(D+1))))
        p0 = _point(p,vertices[1],Val(D),Float64)
        differences = ntuple(i -> _point(p,vertices[i+1],Val(D),Float64)-p0,Val(D))
        A = SMatrix{D,D}(ntuple(k -> 2differences[mod1(k,D)][(k-1)÷D+1],Val(D*D)))
        rhs = SVector{D}(ntuple(i -> sum(abs2,differences[i]),Val(D)))
        centers[s] = p0 + A\rhs
        for j in 2:D+1, i in 1:j-1
            push!(edges,(vertices[i],vertices[j]))
        end
        for omit in 1:D+1
            facet = ntuple(k -> vertices[k < omit ? k : k+1],Val(D))
            previous = get(facets,facet,(0,0))[1]
            facets[facet] = (previous == 0 ? s : previous,previous == 0 ? 0 : s)
            if previous != 0 && norm(centers[s]-centers[previous]) <= 256eps(Float64)*max(1,norm(centers[s]),norm(centers[previous]))
                for j in 2:D, i in 1:j-1
                    push!(candidates,(facet[i],facet[j]))
                end
            end
        end
    end
    # Generic sites need no dual-rank checks. Only edges touching collapsed
    # dual edges can be artificial triangulation diagonals.
    isempty(candidates) && return collect(edges)
    incident = Dict(edge => Int[] for edge in candidates)
    for s in axes(simplices,2), j in 2:D+1, i in 1:j-1
        edge = minmax(Int(simplices[i,s]),Int(simplices[j,s]))
        haskey(incident,edge) && push!(incident[edge],s)
    end
    rays = Dict{Tuple{Int,Int},Vector{SVector{D,Float64}}}()
    for (facet, adjacent) in facets
        adjacent[2] == 0 || continue
        any((facet[i],facet[j]) in candidates for j in 2:D for i in 1:j-1) || continue
        normal = _facet_normal(p,facet,Val(D))
        for j in 2:D, i in 1:j-1
            edge = (facet[i],facet[j])
            edge in candidates && push!(get!(()->SVector{D,Float64}[],rays,edge),normal)
        end
    end
    for (edge, adjacent) in incident
        base = centers[first(adjacent)]
        directions = [centers[s]-base for s in adjacent[2:end]]
        append!(directions, get(rays,edge,SVector{D,Float64}[]))
        if isempty(directions)
            delete!(edges,edge)
            continue
        end
        # Absolute tolerance is in rescaled coordinates, so identical dual
        # vertices do not create a false facet through roundoff.
        dual = reduce(hcat,directions)
        rank(dual; atol=256eps(Float64)*max(1,norm(base)), rtol=256eps(Float64)) >= D-1 || delete!(edges,edge)
    end
    return collect(edges)
end

function _facet_normal(p,facet,::Val{2})
    delta = _point(p,facet[2],Val(2),Float64)-_point(p,facet[1],Val(2),Float64)
    return normalize(SVector(-delta[2],delta[1]))
end
function _facet_normal(p,facet,::Val{3})
    a,b,c = map(i -> _point(p,i,Val(3),Float64),facet)
    return normalize(cross(b-a,c-a))
end
function _facet_normal(p,facet,::Val{D}) where D
    p0 = p[:,facet[1]]
    A = reduce(vcat,[transpose(p[:,v]-p0) for v in facet[2:end]])
    return SVector{D}(svd(A;full=true).V[:,end])
end
