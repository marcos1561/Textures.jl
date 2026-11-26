_default_rtol(M) = sqrt(eps(float(eltype(M))))

function _check_tensor(M)
    size(M,1) == size(M,2) && size(M,1) > 0 || throw(DimensionMismatch("tensor must be a nonempty square matrix"))
    all(isfinite,M) || throw(ArgumentError("tensor entries must be finite"))
end
function _check_pair(M,C)
    _check_tensor(M); _check_tensor(C)
    size(M) == size(C) || throw(DimensionMismatch("tensor dimensions must agree"))
end

function _metric_spectrum(M,rtol)
    _check_tensor(M)
    isfinite(rtol) && rtol >= 0 || throw(ArgumentError("rtol must be finite and nonnegative"))
    isapprox(M,transpose(M); rtol,atol=0) || throw(ArgumentError("texture must be symmetric"))
    E = eigen(Symmetric(float.(M)))
    tol = rtol * maximum(abs,E.values)
    minimum(E.values) >= -tol || throw(DomainError(M,"texture must be positive semidefinite"))
    return E,tol
end

function _metric_inverse(M; singular::Symbol=:pinv,rtol=_default_rtol(M))
    singular in (:pinv,:error) || throw(ArgumentError("singular must be :pinv or :error"))
    E,tol = _metric_spectrum(M,rtol)
    if singular === :error
        i = findfirst(x -> x <= tol,E.values)
        i === nothing || throw(SingularException(i))
    end
    values = map(x -> x > tol ? inv(x) : zero(x), E.values)
    return E.vectors * Diagonal(values) * transpose(E.vectors)
end

"""Geometrical texture rate `B = C + C'` (Eq. C.8). Accepts one matrix or a field."""
geometrical_rate(C::AbstractMatrix{<:Real}) = C + transpose(C)
geometrical_rate(C::AbstractArray{<:StaticMatrix}) = map(geometrical_rate,C)

"""
    velocity_gradient(M, C; singular=:pinv, rtol=sqrt(eps(T)))

Statistical velocity gradient `W = M⁺ C` (Eq. 17), with spatial derivative on
the first index: `W[i,j] = ∂v[j]/∂x[i]` for affine motion. Uses the symmetric
texture's spectral inverse, never an identity replacement. Rank-deficient cells
use a Moore–Penrose inverse by default; `singular=:error` requires full rank.
"""
function velocity_gradient(M::AbstractMatrix{<:Real},C::AbstractMatrix{<:Real}; kwargs...)
    _check_pair(M,C)
    return _metric_inverse(M; kwargs...)*C
end

"""Symmetric part of `W`: `V = (M⁺ C + C' M⁺)/2` (Eq. 18)."""
function strain_rate(M::AbstractMatrix{<:Real},C::AbstractMatrix{<:Real}; kwargs...)
    W = velocity_gradient(M,C; kwargs...)
    return (W+transpose(W))/2
end

"""
Antisymmetric part of `W`: `Omega = (M⁺ C - C' M⁺)/2` (Eq. 19).
For a counterclockwise 2D rigid rotation of angular speed `w`, `Omega[1,2]=w`.
"""
function rotation_rate(M::AbstractMatrix{<:Real},C::AbstractMatrix{<:Real}; kwargs...)
    W = velocity_gradient(M,C; kwargs...)
    return (W-transpose(W))/2
end

"""Topological rearrangement rate `P = -(M⁺ T + T M⁺)/4` (Eq. 20)."""
function rearrangement_rate(M::AbstractMatrix{<:Real},T::AbstractMatrix{<:Real}; kwargs...)
    _check_pair(M,T)
    issymmetric(T) || throw(ArgumentError("topological rate must be symmetric"))
    A = _metric_inverse(M; kwargs...)*T
    return -(A+transpose(A))/4
end

"""Compute `(W, V, Omega, P)`, sharing one spectral texture inverse per cell."""
function relative_deformations(M::AbstractMatrix{<:Real},C::AbstractMatrix{<:Real},T::AbstractMatrix{<:Real}; kwargs...)
    _check_pair(M,C); _check_pair(M,T)
    issymmetric(T) || throw(ArgumentError("topological rate must be symmetric"))
    inverse = _metric_inverse(M; kwargs...)
    W,A = inverse*C,inverse*T
    return (W=W,V=(W+transpose(W))/2,Omega=(W-transpose(W))/2,P=-(A+transpose(A))/4)
end

for f in (:velocity_gradient,:strain_rate,:rotation_rate,:rearrangement_rate)
    @eval function $f(M::AbstractArray{<:StaticMatrix}, C::AbstractArray{<:StaticMatrix}; kwargs...)
        axes(M) == axes(C) || throw(DimensionMismatch("tensor fields must have identical axes"))
        return map((m,c) -> $f(m,c; kwargs...), M,C)
    end
end
function relative_deformations(M::AbstractArray{<:StaticMatrix},C::AbstractArray{<:StaticMatrix},T::AbstractArray{<:StaticMatrix}; kwargs...)
    axes(M) == axes(C) == axes(T) || throw(DimensionMismatch("tensor fields must have identical axes"))
    # Tuple-of-arrays is convenient for downstream plotting and averaging.
    rates = map((m,c,t) -> relative_deformations(m,c,t; kwargs...),M,C,T)
    return (W=map(r -> r.W,rates),V=map(r -> r.V,rates),
            Omega=map(r -> r.Omega,rates),P=map(r -> r.P,rates))
end

function _positive_log(M,invalid)
    invalid in (:error,:nan) || throw(ArgumentError("invalid must be :error or :nan"))
    E,tol = _metric_spectrum(M,_default_rtol(M))
    if any(x -> x <= tol,E.values)
        invalid === :error && throw(DomainError(M,"internal strain requires positive definite textures"))
        return map(_ -> oftype(float(zero(eltype(M))),NaN),M)
    end
    return E.vectors * Diagonal(log.(E.values)) * transpose(E.vectors)
end

"""
    internal_strain(M, reference=I; invalid=:error)

Statistical internal strain `U = (log(M)-log(reference))/2` (Eq. 14).
The reference can be a positive scalar (an isotropic eigenvalue), `I`, or a
positive definite matrix. Matrix logarithms are taken separately, including
when M and the reference do not commute. Average textures before calling this.
Zero/rank-deficient textures have undefined strain; `invalid=:nan` marks them.
"""
function internal_strain(M::AbstractMatrix{<:Real},reference=I; invalid::Symbol=:error)
    logM = _positive_log(M,invalid)
    if reference isa Real || reference isa UniformScaling
        lambda = reference isa UniformScaling ? reference.λ : reference
        isfinite(lambda) && lambda > 0 || throw(DomainError(lambda,"reference eigenvalue must be positive"))
        return (logM-log(lambda)*one(logM))/2
    end
    _check_pair(M,reference)
    return (logM-_positive_log(reference,invalid))/2
end
internal_strain(M::AbstractArray{<:StaticMatrix},reference=I; kwargs...) =
    map(m -> internal_strain(m,reference; kwargs...),M)
function internal_strain(M::AbstractArray{<:StaticMatrix},reference::AbstractArray{<:StaticMatrix}; kwargs...)
    axes(M) == axes(reference) || throw(DimensionMismatch("texture and reference fields must have identical axes"))
    return map((m,r) -> internal_strain(m,r; kwargs...),M,reference)
end

"""Pack a symmetric matrix's upper triangle in row order: `(xx, xy, yy)` in 2D."""
function pack_symmetric(M::AbstractMatrix{<:Real})
    _check_tensor(M)
    issymmetric(M) || throw(ArgumentError("matrix must be symmetric"))
    D = size(M,1)
    return [M[i,j] for i in 1:D for j in i:D]
end
function pack_symmetric(M::StaticMatrix{D,D,T}) where {D,T<:Real}
    issymmetric(M) || throw(ArgumentError("matrix must be symmetric"))
    return SVector{D*(D+1)÷2,T}(Tuple(M[i,j] for i in 1:D for j in i:D))
end

"""Reconstruct a symmetric matrix from row-ordered upper-triangle coefficients."""
function unpack_symmetric(v::AbstractVector{<:Real})
    Base.require_one_based_indexing(v)
    n = length(v)
    D = (isqrt(1+8n)-1)÷2
    D > 0 && D*(D+1)÷2 == n || throw(DimensionMismatch("coefficient count must be a positive triangular number"))
    result = Matrix{eltype(v)}(undef,D,D)
    k = 0
    for i in 1:D, j in i:D
        k += 1
        result[i,j] = result[j,i] = v[k]
    end
    return result
end
function unpack_symmetric(v::StaticVector{K,T}) where {K,T<:Real}
    D = (isqrt(1+8K)-1)÷2
    D > 0 && D*(D+1)÷2 == K || throw(DimensionMismatch("coefficient count must be a positive triangular number"))
    return SMatrix{D,D,T}(ntuple(Val(D*D)) do k
        i,j = minmax(mod1(k,D),(k-1)÷D+1)
        v[(i-1)*(2D-i+2)÷2+j-i+1]
    end)
end
