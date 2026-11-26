function _frame_changes(g,f0::Frame,f1::Frame,dt,n)
    d0,d1 = _identity_links(f0.links,f0.ids),_identity_links(f1.links,f1.ids)
    common = sort!([key for key in keys(d0) if haskey(d1,key)])
    conserved0,conserved1 = [d0[k] for k in common],[d1[k] for k in common]
    disappeared = [d0[k] for k in keys(d0) if !haskey(d1,k)]
    appeared = [d1[k] for k in keys(d1) if !haskey(d0,k)]
    geo = geometrical_sum(g,f0.points,f1.points,conserved0;
                          dt,links1=conserved1,points_per_link=n)
    topo = _topological_sum(g,f0.points,f1.points,disappeared,appeared,dt,n)
    return (C=geo.C,conserved_count=geo.count,transport=geo.transport,topo...)
end

function _pair_sums(g,f0::Frame,f1::Frame,dt,n)
    _time_step(dt); _sampling_options(n)
    m0 = texture_sum(g,f0.points,f0.links; points_per_link=n)
    m1 = texture_sum(g,f1.points,f1.links; points_per_link=n)
    delta = _frame_changes(g,f0,f1,dt,Int(n))
    # Pool links from both endpoint times before taking nonlinear operations.
    return (sum_M=(m0.sum .+ m1.sum)./2,count=(m0.count .+ m1.count)./2,
            count0=m0.count,count1=m1.count,delta...)
end

function _finish_analysis(s; reference=nothing,singular=:pinv,rtol=nothing)
    M = cellnormalize(s.sum_M,s.count)
    C = cellnormalize(s.C,s.count)
    T = cellnormalize(s.T,s.count)
    transport = cellnormalize(s.transport,s.count)
    rates = rtol === nothing ? relative_deformations(M,C,T; singular) : relative_deformations(M,C,T; singular,rtol)
    U = reference === nothing ? nothing : internal_strain(M,reference; invalid=:nan)
    return (M=M,C=C,B=geometrical_rate(C),T=T,rates...,U=U,transport=transport,
            count=s.count,count0=s.count0,count1=s.count1,
            conserved_count=s.conserved_count,appeared_count=s.appeared_count,
            disappeared_count=s.disappeared_count)
end

function _accumulate_sums(a,b)
    fields = map(values(a),values(b)) do x,y
        # Keep reusable storage when types agree, but do not round later
        # Float64 frames into the first pair's Float32 accumulator.
        if eltype(x) === eltype(y)
            x .+= y
            x
        else
            x .+ y
        end
    end
    return NamedTuple{keys(a)}(fields)
end

"""
    analyze(grid, frame0::Frame, frame1::Frame; dt, points_per_link=3,
            reference=nothing, singular=:pinv, rtol=...)

Compute per-cell `M,C,B,T,W,V,Omega,P`, optional `U`, transport, and sample counts.
Normalize extensive rates by the mean of the **total** link counts at both times,
not by conserved/appeared/disappeared counts. M uses pooled endpoint textures.
Site IDs match original networks without retriangulating a reduced set of sites;
links incident on a birth/death contribute to topology. Empty cells return zero
rates; undefined internal strain is NaN. All tensor fields use Cartesian components,
including on polar grids. `transport` is the incoming texture rate, not rank-3 J.
"""
function analyze(g::AbstractGrid,f0::Frame,f1::Frame; dt,points_per_link=3,
                 reference=nothing,singular::Symbol=:pinv,rtol=nothing)
    sums = _pair_sums(g,f0,f1,dt,points_per_link)
    return _finish_analysis(sums; reference,singular,rtol)
end

"""
    analyze(grid, points0, points1; dt, links=VoronoiLinks(), ids0=..., ids1=..., ...)

Generate each frame's links with a callable and analyze it. For measured or
precomputed networks, construct `Frame`s with the original links instead.
"""
function analyze(g::AbstractGrid,p0,p1; dt,links=VoronoiLinks(),
                 ids0=collect(1:_npoints(p0)),ids1=collect(1:_npoints(p1)),kwargs...)
    return analyze(g,Frame(p0,links(p0); ids=ids0),Frame(p1,links(p1); ids=ids1); dt,kwargs...)
end

"""
    analyze_series(grid, frames0, frames1; dt, points_per_link=3, ...)

Pool extensive statistics over corresponding pairs of `Frame`s, then normalize
once and compute nonlinear rates. Inputs can be iterators and have variable site
counts. `dt` is a positive scalar or one positive interval per pair. Every pair
has equal weight; use fixed intervals for a uniform time average. Unequal iterator
lengths and empty series are rejected.
"""
function analyze_series(g::AbstractGrid,frames0,frames1; dt,points_per_link=3,
                        reference=nothing,singular::Symbol=:pinv,rtol=nothing)
    _sampling_options(points_per_link)
    scalar_dt = dt isa Real
    scalar_dt && _time_step(dt)
    # zip alone would silently discard unmatched trailing frames.
    i0,i1 = iterate(frames0),iterate(frames1)
    it = scalar_dt ? nothing : iterate(dt)
    sums = nothing
    while i0 !== nothing || i1 !== nothing
        (i0 === nothing || i1 === nothing) && throw(DimensionMismatch("frame iterators must have equal lengths"))
        !scalar_dt && it === nothing && throw(DimensionMismatch("one dt is required per frame pair"))
        f0,state0 = i0; f1,state1 = i1
        interval = scalar_dt ? dt : first(it)
        next = _pair_sums(g,f0,f1,interval,points_per_link)
        if sums === nothing
            sums = next
        else
            sums = _accumulate_sums(sums,next)
        end
        i0,i1 = iterate(frames0,state0),iterate(frames1,state1)
        scalar_dt || (it = iterate(dt,last(it)))
    end
    sums === nothing && throw(ArgumentError("at least one frame pair is required"))
    !scalar_dt && it !== nothing && throw(DimensionMismatch("too many time intervals"))
    return _finish_analysis(sums; reference,singular,rtol)
end
