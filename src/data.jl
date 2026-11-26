_pointdim(::AbstractVector{<:StaticVector{D,<:Real}}) where D = D
_pointdim(p::AbstractMatrix{<:Real}) = size(p, 1)
_npoints(p::AbstractVector{<:StaticVector}) = length(p)
_npoints(p::AbstractMatrix{<:Real}) = size(p, 2)
_coordtype(::AbstractVector{<:StaticVector{D,T}}) where {D,T} = T
_coordtype(p::AbstractMatrix{<:Real}) = eltype(p)

@inline _point(p::AbstractVector{<:StaticVector}, i, ::Val{D}, ::Type{T}) where {D,T} = SVector{D,T}(p[i])
@inline _point(p::AbstractMatrix{<:Real}, i, ::Val{D}, ::Type{T}) where {D,T} =
    SVector{D,T}(ntuple(d -> p[d,i], Val(D)))

function _validate_points(p)
    Base.require_one_based_indexing(p)
    D = _pointdim(p)
    D > 0 || throw(ArgumentError("points need at least one coordinate"))
    T = _coordtype(p)
    isconcretetype(T) || throw(ArgumentError("coordinate type must be concrete"))
    all(isfinite, p isa AbstractMatrix ? p : Iterators.flatten(p)) ||
        throw(ArgumentError("point coordinates must be finite"))
    return D
end

_nlinks(links::AbstractVector) = length(links)
_nlinks(links::AbstractMatrix{<:Integer}) = size(links, 2)
@inline _link(links::AbstractVector, i) = (Int(links[i][1]), Int(links[i][2]))
@inline _link(links::AbstractMatrix{<:Integer}, i) = (Int(links[1,i]), Int(links[2,i]))

function _validate_links(links, n)
    Base.require_one_based_indexing(links)
    if links isa AbstractMatrix
        size(links, 1) == 2 || throw(DimensionMismatch("link matrices must have shape (2, number_of_links)"))
    end
    for k in 1:_nlinks(links)
        if links isa AbstractVector
            l = links[k]
            length(l) == 2 && all(x -> x isa Integer, l) ||
                throw(ArgumentError("each link must contain two integer indices"))
        end
        a, b = _link(links, k)
        1 <= a <= n && 1 <= b <= n || throw(BoundsError(1:n, (a,b)))
        a != b || throw(ArgumentError("a link must join two different points"))
    end
    return nothing
end

function _validate_ids(ids, n)
    Base.require_one_based_indexing(ids)
    ids isa AbstractVector || throw(ArgumentError("IDs must be a vector"))
    length(ids) == n || throw(DimensionMismatch("one unique ID is required per point"))
    allunique(ids) || throw(ArgumentError("point IDs must be unique"))
    return nothing
end

"""
    Frame(points, links; ids=1:number_of_points)

A network snapshot. Points are a vector of `SVector{D}` or a `(D, P)` coordinate
matrix; links are pairs of **1-based** point indices or a `(2, L)` integer matrix.
Undirected links are canonicalized and deduplicated. IDs must be unique, hashable,
and orderable; they track sites across reordered frames, births, and deaths.
The point and ID arrays are borrowed: do not mutate them during analysis.
"""
struct Frame{P,L,I}
    points::P
    links::L
    ids::I
    function Frame(points, links; ids=collect(1:_npoints(points)))
        _validate_points(points)
        _validate_links(links, _npoints(points))
        _validate_ids(ids, _npoints(points))
        canonical = canonical_links(links)
        new{typeof(points),typeof(canonical),typeof(ids)}(points, canonical, ids)
    end
end

"""Return sorted, unique undirected pairs `(min(i,j), max(i,j))`. Self links are rejected."""
function canonical_links(links)
    if links isa AbstractMatrix
        size(links, 1) == 2 || throw(DimensionMismatch("links must have two rows"))
    end
    result = Vector{Tuple{Int,Int}}(undef, _nlinks(links))
    for k in eachindex(result)
        if links isa AbstractVector
            length(links[k]) == 2 && all(x -> x isa Integer, links[k]) ||
                throw(ArgumentError("each link must contain two integer indices"))
        end
        a,b = _link(links, k)
        a > 0 && b > 0 || throw(ArgumentError("link indices must be positive"))
        a != b || throw(ArgumentError("self links are not allowed"))
        result[k] = minmax(a,b)
    end
    return unique!(sort!(result))
end

"""Partition undirected links into `(appeared, disappeared, conserved)` in sorted order."""
function linkchanges(links0, links1)
    l0, l1 = canonical_links(links0), canonical_links(links1)
    s0, s1 = Set(l0), Set(l1)
    return (appeared=filter(l -> !(l in s0), l1),
            disappeared=filter(l -> !(l in s1), l0),
            conserved=filter(l -> l in s1, l0))
end

function _identity_links(links, ids)
    _validate_ids(ids, length(ids))
    _validate_links(links, length(ids))
    K = eltype(ids)
    result = Dict{Tuple{K,K},Tuple{Int,Int}}()
    for k in 1:_nlinks(links)
        a,b = _link(links, k)
        if isless(ids[b], ids[a])
            a,b = b,a
        end
        result[(ids[a],ids[b])] = (a,b)
    end
    return result
end

"""Replace each pair of point indices with a canonical pair of persistent point IDs."""
function linkids(links, ids)
    _validate_ids(ids, length(ids))
    _validate_links(links, length(ids))
    return [minmax(ids[a],ids[b]) for (a,b) in (_link(links,k) for k in 1:_nlinks(links))]
end

"""
    commonlinks(links0, links1, ids0, ids1)

Return `(first, second)`, corresponding index pairs for links present in both
frames. Endpoints are oriented by persistent IDs, even if point order changes.
"""
function commonlinks(links0, links1, ids0, ids1)
    d0, d1 = _identity_links(links0, ids0), _identity_links(links1, ids1)
    keys01 = sort!([key for key in keys(d0) if haskey(d1,key)])
    return (first=[d0[key] for key in keys01], second=[d1[key] for key in keys01])
end
commonlinks(f0::Frame, f1::Frame) = commonlinks(f0.links, f1.links, f0.ids, f1.ids)

_selectpoints(p::AbstractVector, inds) = p[inds]
_selectpoints(p::AbstractMatrix, inds) = p[:,inds]

"""
    commondata(points0, points1, ids0, ids1)

Match points by unique ID, preserving the order of the first frame. Return
`(first, second, ids)`; input coordinate layouts are preserved.
"""
function commondata(points0, points1, ids0, ids1)
    _validate_points(points0); _validate_points(points1)
    _validate_ids(ids0, _npoints(points0)); _validate_ids(ids1, _npoints(points1))
    lookup = Dict(id => i for (i,id) in enumerate(ids1))
    i0 = findall(id -> haskey(lookup,id), ids0)
    i1 = [lookup[ids0[i]] for i in i0]
    return (first=_selectpoints(points0,i0), second=_selectpoints(points1,i1), ids=ids0[i0])
end
