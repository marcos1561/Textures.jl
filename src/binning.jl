function _sampling_options(points_per_link)
    points_per_link isa Integer && !(points_per_link isa Bool) && points_per_link >= 1 ||
        throw(ArgumentError("points_per_link must be a positive integer"))
    return Int(points_per_link)
end
function _time_step(dt)
    dt isa Real && isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be positive and finite"))
    return dt
end
@inline _sample(k, n, ::Type{T}) where T = n == 1 ? T(0.5) : T(k-1)/T(n-1)

function _validate_network(g, points, links)
    _validate_points(points) == ndims(g) || throw(DimensionMismatch("points and grid must have the same dimension"))
    _validate_links(links, _npoints(points))
end

function _check_buffers(g, buffers, inputs)
    for b in buffers
        Base.require_one_based_indexing(b)
        size(b) == size(g) || throw(DimensionMismatch("buffers must have grid shape $(size(g))"))
        for input in inputs
            Base.mightalias(b,input) && throw(ArgumentError("output buffers must not alias inputs"))
        end
    end
    for i in eachindex(buffers), j in 1:i-1
        Base.mightalias(buffers[i],buffers[j]) && throw(ArgumentError("output buffers must not alias each other"))
    end
end

function _tensorzeros(g::AbstractGrid{G,D}, ::Type{T}) where {G,D,T}
    return fill(zero(SMatrix{D,D,T,D*D}), size(g))
end

"""
    texture_sum(grid, points, links; points_per_link=3) -> (sum, count)

Bin `ell * ell'` along each link, using Grids' cell lookup and axis order.
Each of `points_per_link` evenly spaced positions contributes one sample;
one sample uses the midpoint. Exterior samples are ignored. Tensors are full
`SMatrix{D,D}` elements in an array shaped `size(grid)`.
"""
function texture_sum(g::AbstractGrid, points, links; points_per_link=3)
    _validate_network(g,points,links)
    n = _sampling_options(points_per_link)
    T = float(_coordtype(points))
    sums, counts = _tensorzeros(g,T), zeros(Int,size(g))
    _texture_kernel!(sums,counts,g,points,links,n,one(T))
    return (sum=sums, count=counts)
end

"""
    texture_sum!(sums, counts, grid, points, links; points_per_link=3, accumulate=false)

Reset and fill reusable tensor/count arrays. `accumulate=true` adds to existing
buffers. Inputs and outputs must not alias. No per-link scratch arrays are made.
Repeated links in this low-level API contribute repeatedly; `Frame` deduplicates.
"""
function texture_sum!(sums::AbstractArray{<:StaticMatrix{D,D,T}}, counts::AbstractArray{<:Integer},
                      g::AbstractGrid{G,D}, points, links;
                      points_per_link=3, accumulate::Bool=false) where {D,T,G}
    _validate_network(g,points,links)
    n = _sampling_options(points_per_link)
    _check_buffers(g,(sums,counts),(points,links))
    if !accumulate
        fill!(sums,zero(eltype(sums))); fill!(counts,0)
    end
    _texture_kernel!(sums,counts,g,points,links,n,one(T))
    return (sum=sums, count=counts)
end

function _texture_kernel!(sums::AbstractArray{<:StaticMatrix{D,D,T}}, counts,
                          g, points, links, n, factor) where {D,T}
    @inbounds for b in 1:_nlinks(links)
        a,z = _link(links,b)
        start = _point(points,a,Val(D),T)
        finish = _point(points,z,Val(D),T)
        ell = finish-start
        m = (ell*transpose(ell))*factor
        for k in 1:n
            t = _sample(k,n,T)
            position = (one(T)-t)*start+t*finish
            I = cellindex(g,position)
            if isinside(g,I)
                sums[I] += m
                counts[I] += 1
            end
        end
    end
    return nothing
end

"""Mean texture per cell; empty cells have the zero tensor."""
function texture(g::AbstractGrid, points, links; kwargs...)
    s = texture_sum(g,points,links; kwargs...)
    return cellnormalize(s.sum,s.count)
end

"""Count link samples per cell, with the same sampling convention as `texture_sum`."""
function linkcount(g::AbstractGrid{G,D}, points, links; points_per_link=3) where {G,D}
    _validate_network(g,points,links)
    n = _sampling_options(points_per_link)
    T = float(_coordtype(points))
    counts = zeros(Int,size(g))
    @inbounds for b in 1:_nlinks(links)
        a,z = _link(links,b)
        start,finish = _point(points,a,Val(D),T),_point(points,z,Val(D),T)
        for k in 1:n
            t = _sample(k,n,T)
            I = cellindex(g,(one(T)-t)*start+t*finish)
            isinside(g,I) && (counts[I] += 1)
        end
    end
    return counts
end

"""
    cellnormalize(sums, counts)

Divide each tensor/scalar by its nonnegative per-cell count. Empty cells return
zero; a zero count with a nonzero sum is rejected. Inputs are never modified.
"""
function cellnormalize(sums::AbstractArray, counts::AbstractArray{<:Real})
    axes(sums) == axes(counts) || throw(DimensionMismatch("sums and counts must have identical axes"))
    return map(sums,counts) do s,n
        isfinite(n) && n >= 0 || throw(ArgumentError("counts must be finite and nonnegative"))
        if iszero(n)
            iszero(s) || throw(ArgumentError("a nonzero sum cannot have zero count"))
            return zero(s / one(n))
        end
        s / n
    end
end

function _validate_geometry(g,p0,p1,l0,l1,dt,n)
    _validate_network(g,p0,l0); _validate_network(g,p1,l1)
    _nlinks(l0) == _nlinks(l1) || throw(DimensionMismatch("corresponding link arrays must have equal lengths"))
    _time_step(dt); _sampling_options(n)
end

"""
    geometrical_sum(grid, points0, points1, links; dt, links1=links, points_per_link=3)

Return extensive `(C, count, transport)` for corresponding conserved links.
`C = sum(ell_mid * (ell1-ell0)' / dt)`, with endpoint-time bin weights averaged.
A sample that crosses a cell boundary contributes half to each cell. `count`
therefore contains half-integers. `transport` is the net incoming texture rate
(`-div J_M` before normalization), including entry/exit at the grid boundary.
`links1` permits different indices in the second frame; orientations must match.
"""
function geometrical_sum(g::AbstractGrid,p0,p1,links; dt, links1=links, points_per_link=3)
    _validate_geometry(g,p0,p1,links,links1,dt,points_per_link)
    T = float(promote_type(_coordtype(p0),_coordtype(p1),typeof(dt)))
    C,transport = _tensorzeros(g,T),_tensorzeros(g,T)
    counts = zeros(T,size(g))
    _geometry_kernel!(C,counts,transport,g,p0,p1,links,links1,T(dt),Int(points_per_link))
    return (C=C, count=counts, transport=transport)
end

"""
    geometrical_sum!(C, count, grid, points0, points1, links; dt,
                     links1=links, transport_buffer=nothing, points_per_link=3,
                     accumulate=false)

Reuse tensor buffers and floating-point counts. Supply `transport_buffer` to
also compute transport. All supplied buffers reset unless `accumulate=true`.
"""
function geometrical_sum!(C::AbstractArray{<:StaticMatrix{D,D,T}}, counts::AbstractArray{<:AbstractFloat},
                         g::AbstractGrid{G,D},p0,p1,links;
                         dt,links1=links,transport_buffer=nothing,points_per_link=3,
                         accumulate::Bool=false) where {D,T,G}
    _validate_geometry(g,p0,p1,links,links1,dt,points_per_link)
    buffers = transport_buffer === nothing ? (C,counts) : (C,counts,transport_buffer)
    _check_buffers(g,buffers,(p0,p1,links,links1))
    if !accumulate
        foreach(b -> fill!(b,zero(eltype(b))),buffers)
    end
    _geometry_kernel!(C,counts,transport_buffer,g,p0,p1,links,links1,T(dt),Int(points_per_link))
    return (C=C,count=counts,transport=transport_buffer)
end

function _geometry_kernel!(C::AbstractArray{<:StaticMatrix{D,D,T}},counts,transport,
                           g,p0,p1,l0,l1,dt,n) where {D,T}
    half = T(0.5)
    @inbounds for b in 1:_nlinks(l0)
        a0,z0 = _link(l0,b); a1,z1 = _link(l1,b)
        s0,e0 = _point(p0,a0,Val(D),T),_point(p0,z0,Val(D),T)
        s1,e1 = _point(p1,a1,Val(D),T),_point(p1,z1,Val(D),T)
        ell0,ell1 = e0-s0,e1-s1
        ellmid,dell = half*(ell0+ell1),(ell1-ell0)/dt
        c = ellmid*transpose(dell)
        mrate = half/dt*(ell0*transpose(ell0)+ell1*transpose(ell1))
        for k in 1:n
            t = _sample(k,n,T)
            I0 = cellindex(g,(one(T)-t)*s0+t*e0)
            I1 = cellindex(g,(one(T)-t)*s1+t*e1)
            if I0 == I1
                if isinside(g,I0)
                    C[I0] += c
                    counts[I0] += one(T)
                end
            else
                if isinside(g,I0)
                    C[I0] += half*c
                    counts[I0] += half
                    transport === nothing || (transport[I0] -= mrate)
                end
                if isinside(g,I1)
                    C[I1] += half*c
                    counts[I1] += half
                    transport === nothing || (transport[I1] += mrate)
                end
            end
        end
    end
    return nothing
end

"""
    topological_sum(grid, points0, points1, links0, links1; dt, points_per_link=3)

Extensive `(T, appeared_count, disappeared_count)` using site indices as identity.
Appearing links use positions at time 1; disappearing links use time 0.
Use `analyze` with `Frame` IDs when sites are reordered, born, or removed.
"""
function topological_sum(g::AbstractGrid,p0,p1,l0,l1; dt,points_per_link=3)
    _validate_network(g,p0,l0); _validate_network(g,p1,l1)
    _npoints(p0) == _npoints(p1) || throw(DimensionMismatch("use Frames with IDs for different site sets"))
    _time_step(dt); _sampling_options(points_per_link)
    lc = linkchanges(l0,l1)
    return _topological_sum(g,p0,p1,lc.disappeared,lc.appeared,dt,Int(points_per_link))
end

function _topological_sum(g,p0,p1,disappeared,appeared,dt,n)
    T = float(promote_type(_coordtype(p0),_coordtype(p1),typeof(dt)))
    sums = _tensorzeros(g,T)
    ca,cd = zeros(Int,size(g)),zeros(Int,size(g))
    _texture_kernel!(sums,ca,g,p1,appeared,n,inv(T(dt)))
    _texture_kernel!(sums,cd,g,p0,disappeared,n,-inv(T(dt)))
    return (T=sums,appeared_count=ca,disappeared_count=cd)
end

"""Compute extensive geometry, topology, and transport for two equally indexed site sets."""
function changes(g::AbstractGrid,p0,p1,l0,l1; dt,points_per_link=3)
    _validate_network(g,p0,l0); _validate_network(g,p1,l1)
    _npoints(p0) == _npoints(p1) || throw(DimensionMismatch("use Frames with IDs for different site sets"))
    lc = linkchanges(l0,l1)
    geo = geometrical_sum(g,p0,p1,lc.conserved; dt,points_per_link)
    topo = topological_sum(g,p0,p1,l0,l1; dt,points_per_link)
    return (C=geo.C,conserved_count=geo.count,transport=geo.transport,topo...)
end
